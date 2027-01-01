"""Collect completed, guarded live-fit observations without extrapolation.

Usage: python3 tests/p5-unit-evidence.py SCRATCH SERVER OUTPUT [PREFIXES]
PREFIXES is a comma-separated list (default: v5-).
The output contains hashes and relative case names, never workspace paths.
Optional scratch validation-grid.json and price-grid.json define required
observations. Append --require-complete to reject missing fits or live workers.
Optional superseded.json maps older case names to the reason they need a new
observation. They remain in historical evidence and do not satisfy coverage.
"""
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys

sys.set_int_max_str_digits(0)
root, server, output = map(Path, sys.argv[1:4])
prefixes = (sys.argv[4] if len(sys.argv) > 4 else "v5-").split(",")


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gate_cost(gate, field):
    if "measurement" in gate:
        value = gate["measurement"]
        return value["arithmetic"][field] + sum(c[field] for c in value["circuits"])
    if "share_layer" in gate:
        return gate["share_layer"]["cost"][field] + gate["circuit"][field]
    return gate.get(field, 0)


q2 = read(server / "inst/docs/p5-q2-results.json")["complete_fit_prices"]
cox = read(server / "inst/docs/p5-cox-results.json")["price_grid"]
superseded_file = root / "superseded.json"
superseded = read(superseded_file) if superseded_file.exists() else {}
completed, unfinished, historical = [], [], []
for case in sorted(root.iterdir()):
    prefix = next((p for p in prefixes if case.name.startswith(p)), None)
    if prefix is None or not case.is_dir():
        continue
    name = case.name[len(prefix):].split("-")
    if len(name) < 4:
        continue
    family, owners, n, p = name[:4]
    owners, n, p = int(owners), int(n), int(p)
    row = {"case": case.name, "family": family, "owners": owners, "n": n, "p": p}
    commands = [read(path) for path in sorted(case.glob("command-*.json"),
                                            key=lambda path: int(path.stem.split("-")[1]))]
    session_file = case / ".live/session.json"
    session = read(session_file) if session_file.exists() else {}
    # Before the first checkpoint the controller still owns and waits for
    # the native child, so R's descendant usage already includes its CPU.
    resident_cpu = session.get("cpu_seconds", 0) if session.get("sequence", 0) else 0
    resources = {"commands": len(commands),
                 "scope": "sum bounded command intervals; excludes evidence archiving and idle between commands",
                 "phases": [c.get("phase", "R") for c in commands],
                 "wall_seconds": sum(c["wall_seconds"] for c in commands),
                 "core_seconds": sum(c.get("R_and_controller_cpu_seconds", 0) for c in commands)
                                 + resident_cpu,
                 "peak_sampled_rss_bytes": max([c.get("sampled_process_tree_rss_bytes", 0) for c in commands] or [0]),
                 "complete_records": all("R_and_controller_cpu_seconds" in c for c in commands),
                 "one_core_per_command": all(len(c.get("affinity", [])) == 1 for c in commands),
                 "all_command_exit_codes_zero": all(c["returncode"] == 0 for c in commands),
                 "max_command_wall_seconds": max([c["wall_seconds"] for c in commands] or [0])}
    row["resources"] = resources
    if "go_memory_limit" in session:
        resources["native_go_memory_limit"] = session["go_memory_limit"]
    row["process_end"] = session.get("process_end", "not ended")
    row["hashes"] = {**session.get("identity", {})}
    fixture = case / "fixture-identity.json"
    gates = case / "gates-state.json"
    if fixture.exists():
        row["fixture_identity"] = read(fixture)
    elif gates.exists():
        row["fixture_identity"] = read(gates)["identity"]
    comparison = case / "comparison.json"
    if comparison.exists():
        row["hashes"]["comparison"] = digest(comparison)
    if (case / "inputs.json").exists():
        row["input_archives"] = read(case / "inputs.json")
    if not comparison.exists() or not resources["all_command_exit_codes_zero"]:
        row["status"] = "unfinished; no fit price"
        checkpoint = case / ".live/checkpoint.json"
        if checkpoint.exists():
            progress = read(checkpoint)
            row["completed_checkpoint"] = {"phase": progress["phase"], "sequence": progress["sequence"],
                                           "model_cost": progress["cost"]}
        unfinished.append(row)
        continue
    observed = read(comparison)
    actual = observed["actual"]
    cert, layer = actual["certificate"], actual["share_layer"]
    assert cert["Complete"] and cert["Pass"] and actual["whole_fit_certificate"], case.name
    assert actual["admitted"] and actual["guard_integrated"], case.name
    assert actual["information_evaluations"] == 1 and not actual["production_release"], case.name
    assert layer["slot_openings"] == 0 and actual["live_session"], case.name
    assert session["status"] == "completed" and row["process_end"] == "waited for native exit", case.name
    assert resources["complete_records"] and resources["one_core_per_command"], case.name
    assert resources["max_command_wall_seconds"] < 900, case.name
    errors = observed["errors"]
    assert errors["coefficient"] < 1e-8 and errors["se"] < 1e-8, case.name
    if family == "multinomial":
        assert errors["loglik"] < 1e-8 * max(1, abs(observed["reference"]["loglik"])), case.name
    else:
        assert all(error < 1e-8 for error in errors.values()), case.name
    row.update(status="completed guarded whole fit", errors=errors,
               certificate={k: float(Fraction(cert[k])) for k in ("Coefficient", "StandardError", "Objective")},
               whole_fit_certificate=True, certificate_pass=True,
               information_evaluations=actual["information_evaluations"],
               score_passes=len(actual["iterations"]),
               precision_refinements=actual.get("fraction_refinements", actual.get("precision_refinements", 0)),
               live_checkpoints=actual["live_checkpoints"], share_layer=layer)
    if family == "cox":
        row["variant"] = observed["variant"]
    elif family == "multinomial":
        row["classes"] = int(name[4]) if len(name)>4 else 4
    else:
        row["correlation"] = name[5] if len(name)>5 else "exchangeable"
    price = dict(layer["cost"])
    for field in ("native_payload_bytes", "scheduled_rounds"):
        price[field] += sum(gate_cost(g, field) for g in actual["gates"].values())
    price = {k: price[k] for k in ("native_payload_bytes", "scheduled_rounds")}
    price["two_relay_legs_bytes"] = 2 * price["native_payload_bytes"]
    price["scope"] = "model, admission and exact joint guards; excludes federation, alignment and relay envelopes"
    row["price"] = price
    candidates = [b for b in (cox if family == "cox" else q2)
                  if b.get("family", "cox") == family and b["n"] == n and b["p"] == p and b["owners"] == owners
                  and (family != "cox" or row["variant"] == "breslow" and b["case"].startswith("breslow-"))
                  and (family == "cox" or b.get("correlation", "exchangeable") == row.get("correlation", "exchangeable"))
                  and (family != "multinomial" or b.get("classes") == row["classes"])]
    if candidates:
        baseline = candidates[0]
        row["baseline"] = baseline
        previous = baseline.get("native_GB", baseline.get("complete_native_GB"))
        if previous is not None:
            row["baseline_to_current_byte_ratio"] = previous * 1e9 / price["native_payload_bytes"]
    if case.name in superseded:
        row["superseded_reason"] = superseded[case.name]
        historical.append(row)
    else:
        completed.append(row)

result = {"production_release": False, "scope": "tests-only synthetic functional checks and prices",
          "outside_review": "rounding, folded return, upload noise premise and packing composition remain pending",
          "builds": read(root / "builds.json"), "unit": read(root / "unit-price.json"),
          "completed": completed, "unfinished": unfinished, "historical": historical}
def observation_key(family, owners, n, p, detail):
    return family, int(owners), int(n), int(p), detail

observed_keys = {observation_key(row["family"], row["owners"], row["n"], row["p"],
                               row.get("variant", row.get("classes", row.get("correlation"))))
                 for row in completed}
coverage = {}
for name in ("validation", "price"):
    path = root / (name + "-grid.json")
    if not path.exists():
        continue
    requested = read(path)
    missing = []
    for args in requested:
        family, owners, n, p = args[:4]
        detail = (args[4] if len(args) > 4 else "breslow") if family == "cox" else (
            int(args[4]) if family == "multinomial" else args[5])
        if observation_key(family, owners, n, p, detail) not in observed_keys:
            missing.append(args)
    coverage[name] = {"requested": requested, "completed": len(requested) - len(missing), "missing": missing}
result["coverage"] = coverage
for name in ("environment", "verification", "process-audit"):
    path = root / (name + ".json")
    if path.exists():
        result[name.replace("-", "_")] = read(path)
if "--require-complete" in sys.argv[5:]:
    assert set(coverage) == {"validation", "price"}, "required grids are missing"
    assert not any(row["missing"] for row in coverage.values()), "required observations are incomplete"
    audit = result.get("process_audit", {})
    assert audit.get("all_native_workers_ended") and audit.get("all_task_processes_ended"), "final process audit is missing or incomplete"
output.write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps({"completed": len(completed), "unfinished": len(unfinished),
                  "historical": len(historical)}))
