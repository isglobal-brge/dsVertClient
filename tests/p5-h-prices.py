"""Import step-H completed full-preprocessing and numerical-fit observations.

Usage: python3 tests/p5-h-prices.py SCRATCH COST_JSON SERVER_JSON GATE_MD
No partial execution earns a price. Native numerical fits do not open a
production gate, and preprocessing prices cannot stand in for fitted models.
"""
import hashlib
import json
from pathlib import Path
import sys


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_record(path):
    resource = json.loads(path.read_text())
    command = resource["command"]
    r = {key: resource.get(key) for key in (
        "status", "exit_code", "workers", "affinity", "nice", "cpu_scope", "contention",
        "wall_seconds", "core_seconds", "peak_rss_bytes", "time_limit_seconds",
        "memory_limit_bytes", "script_sha256", "watchdog_sha256")}
    r.update(id=path.parent.name, price=None, scope="diagnostic-only",
             full_protected_fit=False, production_release=False)
    binary = Path(command[2] if Path(command[0]).name == "Rscript" else command[0])
    r["binary_sha256"] = digest(binary)
    fixture = path.parent / "fixture"
    inputs = list(fixture.glob("*input.json"))
    if len(inputs) == 1:
        profile = json.loads(inputs[0].read_text())
        r.update(input_sha256=digest(inputs[0]), owners=profile.get("Owners"),
                 rows=len(profile.get("X", profile.get("Y", []))),
                 family=profile.get("Family", "cox" if "Time" in profile else "multinomial"))
        if "Time" in profile:
            r["events"] = len({(a, b) for a, b, d in zip(
                profile["Time"], profile["Strata"], profile["Status"]) if d})
    logs = (path.parent / "run.log").read_text(errors="replace")
    logs += "\n".join(p.read_text(errors="replace") for p in fixture.glob("*.err"))
    if r["status"] != "completed" and "test timed out after" in logs:
        r["status"] = "censored-time"
    cancel = path.parent / "cancel-note.json"
    if cancel.exists():
        r.update(status="cancelled-superseded", note=json.loads(cancel.read_text())["reason"])
    if r["status"] != "completed":
        return r
    result_files = list(fixture.glob("*-results.json"))
    if result_files:
        if len(result_files) != 1:
            raise ValueError("ambiguous completed fit result")
        result = json.loads(result_files[0].read_text())
        r["result_sha256"] = digest(result_files[0])
        if result_files[0].name == "cox-results.json":
            if len(result) != 1:
                raise ValueError("one fit per command required")
            result = next(iter(result.values()))
        if result.get("whole_fit_certificate") is False or not all(
                result.get("certificate", {}).get(k) for k in ("Pass", "Complete")):
            raise ValueError("completed fit lacks a whole-fit certificate")
        if not result.get("reference_errors"):
            raise ValueError("completed fit lacks its R comparison")
        r.update(scope="native-numerical-fit", result=result, owners=result["owners"],
                 family=result.get("family", r.get("family")),
                 rows=result.get("n", r.get("rows")))
        r["price"] = dict(native_serialized_bytes=result["chain"]["serialized_payload_bytes"]
                          + result.get("engine_peer_bytes", 0),
                          scheduled_rounds=result["chain"]["scheduled_rounds"] + result.get("engine_rounds", 0),
                          preprocessing=result.get("preprocessing", "chain-only"),
                          excludes=["production admission/entry", "DSI/federation encoding"])
        if result.get("preprocessing") == "dealer":
            r["price"]["excludes"].append("real engine preprocessing")
        if not result.get("guard_integrated", False):
            r["price"]["excludes"].append("integrated protected influence guard")
        return r
    prep = path.parent.parent / (path.parent.name.removeprefix("native-") + ".json")
    if prep.exists():
        result = json.loads(prep.read_text())
        if not result.get("whole_preprocessing") or not result.get("checks_unchanged"):
            raise ValueError("preprocessing is incomplete")
        r.update(scope="native-checked-preprocessing", result=result,
                 result_sha256=digest(prep), owners=result["owners"],
                 price=dict(raw_peer_bytes=result["generation_peer_bytes"],
                            rounds=result["generation_rounds"],
                            includes="complete checked generation; process time includes functional validation",
                            excludes="DSI/federation encoding; generation bytes exclude validation opens"))
        return r
    batches = [json.loads(line[len("P5_INTEGER_BATCH "):]) for line in logs.splitlines()
               if line.startswith("P5_INTEGER_BATCH ")]
    if batches:
        if len(batches) != 1 or batches[0]["status"] != "completed":
            raise ValueError("incomplete integer batch")
        result = batches[0]
        r.update(scope="native-integer-batch", result=result, owners=result["owners"],
                 price=dict(raw_peer_bytes=result["raw_peer_bytes"], rounds=result["rounds"],
                            bytes_per_request=result["raw_peer_bytes"] / result["batch"]))
    return r


def main(args):
    root, cost_path, server_path, gate_path = map(Path, args)
    records = [read_record(p) for p in sorted(root.glob("native-h-*/resources.json"))]
    costs = json.loads(cost_path.read_text())
    costs["step_h_records"] = records
    lines = []
    for key, value in costs.items():
        encoded = ("[\n" + ",\n".join("    " + json.dumps(v, separators=(",", ":")) for v in value)
                   + "\n  ]") if isinstance(value, list) and value else json.dumps(value, separators=(",", ":"))
        lines.append("  " + json.dumps(key) + ": " + encoded)
    cost_path.write_text("{\n" + ",\n".join(lines) + "\n}\n")
    server_path.write_text(json.dumps(dict(scope="step-H native observations; no production accepted case",
                                           records=records), indent=2) + "\n")
    heading = "## Step H full preprocessing and fitted-model evidence"
    gate = gate_path.read_text().split(heading)[0].rstrip()
    lines = [heading, "", "All n=100,000 gate decisions remain undecided; no extrapolated price is substituted.",
             "Only completed, checked trials receive a price. Native numerical fits exclude production admission/entry and DSI encoding.",
             "Dealer and missing-guard exclusions remain explicit in the ledger. Entry retains the test dealer; piece A remains deferred.", "",
             "| Trial | Status | Scope | Nice | Native GB | Wall s | CPU s | Peak MB |",
             "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |"]
    for r in records:
        price = r["price"] or {}
        size = price.get("native_serialized_bytes", price.get("raw_peer_bytes"))
        size = "unknown" if size is None else f"{size/1e9:.3f}"
        lines.append(f'| {r["id"]} | {r["status"]} | {r["scope"]} | {r["nice"]} | {size} | {r["wall_seconds"]:.2f} | {r["core_seconds"]:.2f} | {r["peak_rss_bytes"]/1e6:.1f} |')
    gate_path.write_text(gate + "\n\n" + "\n".join(lines) + "\n")
    print(f"Imported {len(records)} step-H trials; {sum(r['price'] is not None for r in records)} completed native prices.")


if __name__ == "__main__":
    main(sys.argv[1:])
