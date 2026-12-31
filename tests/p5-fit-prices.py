"""Import bounded native numerical-fit observations without local paths.

Usage: python3 tests/p5-fit-prices.py SCRATCH COST_JSON SERVER_JSON
Only watchdog completion plus the R reference/certificate result earns a price.
Native numerical fits exclude production admission and entry; each record states
whether the protected influence guard is integrated and how it is preprocessed.
"""
import hashlib
import json
from pathlib import Path
import sys

root, target, server_target = map(Path, sys.argv[1:])
prices = json.loads(target.read_text())
records = []
for path in sorted(root.glob("native-f-*/resources.json")):
    resource = json.loads(path.read_text())
    command = resource["command"]
    if len(command) < 6 or command[1] not in ("tests/p5/test-cox-engine.R", "tests/p5/test-gee-engine.R"):
        continue
    is_cox = "cox" in command[1]
    result_path = path.parent / "fixture" / ("cox-results.json" if is_cox else "gee-results.json")
    input_path = path.parent / "fixture" / (command[4]+"-input.json" if is_cox else "input.json")
    input_profile = json.loads(input_path.read_text()) if input_path.exists() else {}
    record = dict(id=path.parent.name, family="cox" if is_cox else command[4],
                  fixture=command[4], owners=int(command[5]),
                  preprocessing=command[6] if is_cox and len(command)>6 else input_profile.get("Backend", "none-required-for-chain-polynomials"),
                  status=resource["status"], runner_status=resource["status"],
                  scope="native-numerical-fit-only", full_protected_fit=False,
                  rows=len(input_profile["X"]) if "X" in input_profile else None,
                  covariates=len(input_profile["X"][0]) if input_profile.get("X") else None,
                  input_sha256=hashlib.sha256(input_path.read_bytes()).hexdigest() if input_path.exists() else None,
                  binary_sha256=hashlib.sha256(Path(command[2]).read_bytes()).hexdigest(),
                  process_tree_wall_seconds=resource["wall_seconds"],
                  process_tree_core_seconds=resource["core_seconds"],
                  process_tree_peak_rss_bytes=resource["peak_rss_bytes"],
                  workers=resource["workers"], affinity=resource["affinity"],
                  cpu_scope=resource["cpu_scope"], contention=resource.get("contention"),
                  script_sha256=resource.get("script_sha256"), watchdog_sha256=resource.get("watchdog_sha256"),
                  source_revision_at_run=resource.get("client_source_revision"),
                  source_dirty_at_run=resource.get("client_source_dirty"),
                  time_limit_seconds=resource["time_limit_seconds"], memory_limit_bytes=resource["memory_limit_bytes"],
                  includes=["chain setup and serialized native chain traffic", "entire numerical fit", "test entry", "engine preprocessing if used"],
                  excludes=["DSI and federation encoding", "production admission and entry", "integrated protected influence guard"])
    logs = "\n".join(p.read_text(errors="replace") for p in (path.parent/"fixture").glob("*") if p.suffix in (".log", ".err"))
    if record["status"] != "completed" and ("test timed out after" in logs or "Cox owner step timed out" in logs):
        record["status"] = "censored-time"
    cancelled = path.parent / "cancel-note.json"
    if cancelled.exists():
        record["status"] = "cancelled-superseded"
    if record["status"] == "completed":
        if not result_path.exists():
            raise ValueError("completion has no checked R result: " + record["id"])
        result = json.loads(result_path.read_text())
        if is_cox:
            if len(result) != 1:
                raise ValueError("one fixture per bounded command required")
            result = next(iter(result.values()))
        if not result["certificate"]["Pass"] or not result["certificate"]["Complete"]:
            raise ValueError("incomplete fit certificate")
        record["result"] = result
        if result.get("guard_integrated"):
            real_guard = result.get("preprocessing", {}).get("backend") == "MASCOT"
            record["preprocessing"] = "MASCOT-guard; chain-bulk" if real_guard else "test-dealer-guard; chain-bulk"
            record["includes"].append("start-band and current-weight final influence guards")
            record["excludes"].remove("integrated protected influence guard")
            if not real_guard:
                record["excludes"].append("real guard preprocessing")
        record["native_serialized_bytes"] = result["chain"]["serialized_payload_bytes"] + result.get("engine_peer_bytes", 0)
        record["native_scheduled_rounds"] = result["chain"]["scheduled_rounds"] + result.get("engine_rounds", 0)
        record["reference"] = "survival::coxph" if is_cox else "geepack::geeglm"
    else:
        record["price"] = None
        record["note"] = "Incomplete/censored trial: no complete fit bytes, time or amortized price. Any late native output is excluded."
    records.append(record)
prices["native_fit_records"] = records
prices["native_fit_scope"] = "Numerical fixtures only; no complete protected fit or n=100000 price. Native traffic is not DSI traffic."
# Retain the compact observation-per-line format of the main ledger.
lines = []
for key, value in prices.items():
    encoded = ("[\n" + ",\n".join("    " + json.dumps(v,separators=(",",":")) for v in value) + "\n  ]") if isinstance(value,list) and value else json.dumps(value,separators=(",",":"))
    lines.append("  " + json.dumps(key) + ": " + encoded)
target.write_text("{\n" + ",\n".join(lines) + "\n}\n")
server_target.write_text(json.dumps(dict(scope=prices["native_fit_scope"],records=records),indent=2)+"\n")
print("Imported",len(records),"native fit trials;",sum(r["status"]=="completed" for r in records),"completed numerical fixtures.")
