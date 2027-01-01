"""Import measured Step P checkpoints; require complete fixed-sample coverage.

Usage: python3 tests/p5-p-evidence.py SCRATCH SERVER OUTPUT
No local paths or generated model columns are copied into committed evidence.
"""
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess
import sys

scratch, server, output = (Path(x).resolve() for x in sys.argv[1:4])
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
resource_keys = ("wall_seconds", "core_seconds", "peak_rss_bytes", "affinity", "workers",
                 "nice", "watchdog_sha256", "contention", "time_limit_seconds", "memory_limit_bytes", "observer", "machine", "kernel")
resources, execution = {}, {}
for path in sorted(scratch.glob("*/resources.json")):
    data = json.loads(path.read_text())
    log = (path.parent / "run.log").read_text()
    ids = [line.split()[1] for line in log.splitlines() if line.startswith("CHECKPOINT ")]
    if ids or path.parent.name.startswith(("sample-prepare-", "price-prepare-")):
        if data["status"] != "completed" or data["exit_code"] or data["workers"] != 1 or data["nice"] != 10:
            raise ValueError(f"unqualified execution: {path.parent.name}")
        if data["wall_seconds"] >= 900 or data["peak_rss_bytes"] > 2_000_000_000:
            raise ValueError("resource limit exceeded")
        resources[path.parent.name] = {key: data[key] for key in resource_keys}
        for name in ids:
            if name in execution:
                raise ValueError("duplicate completed execution")
            execution[name] = path.parent.name
records = {p.stem: json.loads(p.read_text()) for p in (scratch / "records").glob("*.json")}
families = ("normal", "skewed", "heavy", "extreme", "interactions", "factors", "cohort")
expected_suite = {f"suite-{m}-{n}-{p}-{f}-1" for m in (2, 3) for n in (300, 1000, 10000)
                  for p in (5, 10, 20) for f in families}
fixture_names = ("ordinary", "no_intercept", "k_five", "isolating", "two_people",
                 "near_isolating", "tiny_perturbation", "duplicate_0.05", "duplicate_1e-05")
expected_fixtures = {f"fixture-{m}-{f}" for m in (2, 3) for f in fixture_names}
expected_prices = {f"price-{m}-100000" for m in (2, 3)}
expected = expected_suite | expected_fixtures | expected_prices
if records.keys() != expected or not expected <= execution.keys():
    raise ValueError(f"incomplete coverage: {len(expected-records.keys())} missing records")

# Resolve each recorded source snapshot to an actual repository commit.
revisions = subprocess.check_output(["git", "log", "-60", "--format=%H"], cwd=server, text=True).splitlines()
snapshots = {}
def revision_for(sources):
    for revision in revisions:
        matches = True
        for name, digest in sources.items():
            result = subprocess.run(["git", "show", f"{revision}:{name}"], cwd=server, capture_output=True)
            if result.returncode or hashlib.sha256(result.stdout).hexdigest() != digest:
                matches = False
                break
        if matches:
            return revision
    raise ValueError("recorded source snapshot is not in repository history")

cases, totals = [], Counter()
for name, record in sorted(records.items()):
    request, result = record["request"], record["result"]
    if result["pass"] != request["NumericalPass"] or not record["numerical_agreement"]:
        raise ValueError("numerical mismatch")
    if result["production_release"] or result["owners"] != request["Owners"] or result["name"] != request["Name"]:
        raise ValueError("scope or identity mismatch")
    if any(request["LocalPass"]) != result["protected_arithmetic"]:
        raise ValueError("protected arithmetic missing or layer one bypassed")
    if result["protected_arithmetic"] and not result["domain_assertions"]:
        raise ValueError("domain assertions missing")
    for i, passed in enumerate(result["pass"]):
        if passed and not request["ExactPass"][i]:
            raise ValueError("unexpected pass against pooled QR")
    if name in expected_suite:
        _, m, n, p, family, rep = name.split("-")
        if request["Name"] != f"{n}/{p}/{family}/{rep}" or request["Rhos"] != ["1", "4"]:
            raise ValueError("fixed stratification or band coverage differs")
    if name in expected_fixtures:
        refused = request["Name"] in {"isolating", "two_people", "near_isolating", "tiny_perturbation", "duplicate_1e-05"}
        if result["pass"] != [not refused, not refused]:
            raise ValueError("named functional fixture differs")
    digest = record["binary_sha256"]
    if digest not in snapshots:
        snapshots[digest] = dict(server_revision=revision_for(record["source_sha256"]),
                                 source_sha256=record["source_sha256"])
    elif snapshots[digest]["source_sha256"] != record["source_sha256"]:
        raise ValueError("one binary attributed to conflicting sources")
    native = result["arithmetic"]["native_payload_bytes"] + sum(c["native_payload_bytes"] for c in result["circuits"])
    rounds = result["arithmetic"]["scheduled_rounds"] + sum(c.get("scheduled_rounds", 0) for c in result["circuits"])
    case = {k: v for k, v in record.items() if k != "source_sha256"}
    case.update(resources=execution[name], native_payload_bytes=native,
                both_relay_legs_bytes=2*native, scheduled_rounds=rounds)
    cases.append(case)
    if name in expected_suite:
        totals["sample_designs"] += 1
        totals["sample_band_decisions"] += len(result["pass"])
        totals["sample_encrypted_arithmetic_executions"] += result["protected_arithmetic"]
        totals["sample_layer_one_refused_designs"] += not result["protected_arithmetic"]
        totals["sample_circuit_bits_opened"] += sum(c.get("output_bits", 0) for c in result["circuits"])
        totals["sample_band_passes"] += sum(result["pass"])
        totals["sample_layer_one_refused_bands"] += sum(not passed for passed in request["LocalPass"])
        totals["sample_layer_two_refused_bands"] += sum(local and not passed for local, passed in zip(request["LocalPass"], result["pass"]))
    if name in expected_prices:
        if result["n"] != 100000 or result["p"] != 20 or result["pass"] != [True]:
            raise ValueError("full-scale price shape or decision differs")
        split = [result["column_owners"].count(i) for i in range(result["owners"])]
        if split != ([10, 10] if result["owners"] == 2 else [7, 7, 6]):
            raise ValueError("price split differs")
        prep = "price-prepare-two" if result["owners"] == 2 else "price-prepare-three"
        case["preparation_resources"] = prep
        case["preparation_plus_native_wall_seconds"] = resources[prep]["wall_seconds"] + resources[execution[name]]["wall_seconds"]
        case["preparation_plus_native_cpu_seconds"] = resources[prep]["core_seconds"] + resources[execution[name]]["core_seconds"]

builds = json.loads((scratch / "builds.json").read_text())
for digest, snapshot in snapshots.items():
    if digest not in builds or builds[digest]["build"]["-tags"] != "dsvert_p5_test":
        raise ValueError("native test build metadata missing")
    snapshot["toolchain"] = builds[digest]

sample_runs = {execution[name] for name in expected_suite | expected_fixtures}
preparation_runs = {name for name in resources if name.startswith("sample-prepare-")}
cpu = sum(resources[name]["core_seconds"] for name in sample_runs | preparation_runs)
pilots = json.loads((scratch / "pilot-runs.json").read_text())
pilot_cpu = sum(run["core_seconds"] for run in pilots if run["sample_or_fixture"])
observer_cpu = sum(resources[name]["observer"]["core_seconds"] for name in sample_runs | preparation_runs)
pilot_observer_cpu = sum(run["observer"]["core_seconds"] for run in pilots if run["sample_or_fixture"])
# The requested three-hour allowance is approximate. Preserve measured evidence
# and explicitly report any overrun, including superseded attempts, instead of
# discarding a complete numerical comparison when this soft target is exceeded.
total_cpu = cpu + pilot_cpu + observer_cpu + pilot_observer_cpu
validations = {}
for name in ("new-cross-checks", "complete-guard-checks", "ordinary-build", "tagged-vet", "production-isolation", "buffer-cross-checks", "buffered-guard-checks", "buffered-vet", "concurrent-guard-checks"):
    path = scratch / name / "resources.json"
    data = json.loads(path.read_text())
    if data["status"] != "completed" or data["exit_code"] or data["workers"] != 1:
        raise ValueError("required validation did not pass on one CPU")
    if data["wall_seconds"] >= 900 or data["peak_rss_bytes"] > 2_000_000_000:
        raise ValueError("validation exceeded command resources")
    validations[name] = {k: data[k] for k in resource_keys}
    validations[name]["log_sha256"] = sha(path.parent / "run.log")
    manifest_path = path.parent / "source.json"
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text())
        validations[name]["source"] = manifest
        validations[name]["server_revision"] = revision_for(manifest["source_sha256"])

concurrent = json.loads((scratch / "concurrent-guard-checks" / "checks.json").read_text())
if concurrent["production_release"] or concurrent["binary_sha256"] not in snapshots:
    raise ValueError("concurrent validation binary or scope differs")
if [group["owners"] for group in concurrent["groups"]] != [2, 3]:
    raise ValueError("concurrent roster coverage differs")
for group in concurrent["groups"]:
    if group["overlapping_processes"] != 2 or [d["name"] for d in group["decisions"]] != ["ordinary", "isolating"]:
        raise ValueError("concurrent overlap or fixtures differ")
    if [d["passed"] for d in group["decisions"]] != [[True, True], [False, False]] or not all(d["numerical_agreement"] for d in group["decisions"]):
        raise ValueError("concurrent numerical decisions differ")
validations["concurrent-guard-checks"]["checks"] = concurrent

out = dict(scope="tests-only native protected guard; fixed sample, not the full Step M grid",
           production_release=False, sample_complete=True, sample_selection="replicate 1; unchanged original 200-draw order",
           families=list(families), n=[300, 1000, 10000], p_before_intercept=[5, 10, 20], owners=[2, 3],
           coverage=dict(totals, functional_fixtures=18, functional_band_decisions=36,
                         full_scale_prices=2, numerical_mismatches=0),
           sample_and_fixtures_with_sample_preparation_cpu_seconds=cpu,
           sample_cpu_including_superseded_attempts=cpu+pilot_cpu,
           sample_watchdog_cpu_seconds=observer_cpu+pilot_observer_cpu,
           final_sample_with_fixtures_preparation_and_watchdog_cpu_seconds=cpu+observer_cpu,
           sample_total_cpu_seconds=total_cpu, requested_approximate_cpu_hours=3,
           total_above_three_hours_seconds=max(0, total_cpu-3*3600), superseded_attempts=pilots,
           payload_scope="keys, ciphertexts, share messages, circuits and checked OTs; no relay envelopes/platform calls",
           round_scope="public dependency schedule; tile payload messages counted separately",
           binaries=snapshots,
           client_tools_sha256={name: sha(Path(__file__).parent / name) for name in
                                ("p5-run.py", "p5-p-continue.py", "p5-p-evidence.py", "p5-p-concurrent.py")},
           resources=resources, validations=validations, cases=cases)
def reject_absolute_paths(value):
    if isinstance(value, str) and Path(value).is_absolute():
        raise ValueError("absolute local path in evidence")
    if isinstance(value, dict):
        for key, child in value.items():
            reject_absolute_paths(key)
            reject_absolute_paths(child)
    if isinstance(value, list):
        for child in value:
            reject_absolute_paths(child)

reject_absolute_paths(out)
output.write_text(json.dumps(out, indent=2) + "\n")
print(json.dumps(dict(coverage=out["coverage"], sample_cpu_seconds=cpu, sample_total_cpu_seconds=total_cpu), indent=2))
