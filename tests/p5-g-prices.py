"""Import step-G watchdog records, retaining incomplete attempts without prices.

Usage: python3 tests/p5-g-prices.py SCRATCH COST_JSON SERVER_JSON GATE_MD
Historical step-F binaries need not remain on disk. A successful conditional
kernel is not a fitted model, and a native price is not a DSI price.
"""
import hashlib
import json
from fractions import Fraction
from pathlib import Path
import sys


def read_record(path):
    resource = json.loads(path.read_text())
    command = resource["command"]
    record = {key: resource.get(key) for key in (
        "status", "exit_code", "workers", "affinity", "cpu_scope", "contention", "wall_seconds",
        "core_seconds", "peak_rss_bytes", "time_limit_seconds", "memory_limit_bytes",
        "script_sha256", "watchdog_sha256")}
    record.update(id=path.parent.name, price=None, scope="native-only",
                  full_protected_fit=False, production_release=False)
    logs = (path.parent / "run.log").read_text(errors="replace")
    logs += "\n".join(p.read_text(errors="replace") for p in (path.parent / "fixture").glob("*.err"))
    if record["status"] != "completed" and "test timed out after" in logs:
        record["status"] = "censored-time"
    if (path.parent / "cancel-note.json").exists():
        record["status"] = "cancelled-superseded"
        record["note"] = json.loads((path.parent / "cancel-note.json").read_text())["reason"]
    binary = Path(command[2] if Path(command[0]).name == "Rscript" else command[0])
    record["binary_sha256"] = hashlib.sha256(binary.read_bytes()).hexdigest()
    inputs = list((path.parent / "fixture").glob("*input.json"))
    if len(inputs) == 1:
        profile = json.loads(inputs[0].read_text())
        record["input_sha256"] = hashlib.sha256(inputs[0].read_bytes()).hexdigest()
        record["owners"] = profile.get("Owners")
        record["rows"] = len(profile.get("X", profile.get("Y", [])))
        record["family"] = profile.get("Family", "cox" if "Time" in profile else "multinomial")
        if "Cluster" in profile:
            record["clusters"] = len(set(profile["Cluster"]))
        if "Group" in profile:
            record["groups"] = len(set(profile["Group"]))
        if "Classes" in profile:
            record["classes"] = profile["Classes"]
        if "Time" in profile:
            record["events"] = len({(time, stratum) for time, stratum, death in
                                    zip(profile["Time"], profile["Strata"], profile["Status"]) if death})
    # A late result after any failure/cancellation never earns a price.
    if record["status"] != "completed":
        return record
    result_files = list((path.parent / "fixture").glob("*-results.json"))
    if result_files:
        if len(result_files) != 1:
            raise ValueError("ambiguous completed result: " + record["id"])
        result = json.loads(result_files[0].read_text())
        record["result_sha256"] = hashlib.sha256(result_files[0].read_bytes()).hexdigest()
        if result_files[0].name == "cox-results.json":
            if len(result) != 1:
                raise ValueError("one fit per command required")
            result = next(iter(result.values()))
        record["result"] = result
        conditional = result.get("whole_fit_certificate") is False
        if conditional:
            bound = result.get("absolute_error_bound")
            if bound is None or not 0 <= Fraction(bound) < Fraction(1, 100000000):
                raise ValueError("completed conditional kernel lacks its likelihood bound")
            record["scope"] = "conditional-laplace-kernel"
        else:
            if not all(result.get("certificate", {}).get(k) for k in ("Pass", "Complete")):
                raise ValueError("completed fit lacks a whole-fit certificate")
            record["scope"] = "native-numerical-fit"
        record["price"] = dict(
            native_serialized_bytes=result["chain"]["serialized_payload_bytes"] + result.get("engine_peer_bytes", 0),
            scheduled_rounds=result["chain"]["scheduled_rounds"] + result.get("engine_rounds", 0),
            excludes=["production admission/entry", "DSI/federation encoding"],
            preprocessing=result.get("preprocessing", "chain-only"))
        if result.get("preprocessing") == "dealer":
            record["price"]["excludes"].append("real engine preprocessing")
        if not result.get("guard_integrated", False):
            record["price"]["excludes"].append("integrated protected influence guard")
        record["owners"] = result["owners"]
        record["rows"] = result["n"]
        return record
    lines = (path.parent / "run.log").read_text().splitlines()
    batch = [json.loads(line[len("P5_INTEGER_BATCH "):]) for line in lines if line.startswith("P5_INTEGER_BATCH ")]
    if batch:
        if len(batch) != 1 or batch[0]["status"] != "completed":
            raise ValueError("incomplete integer batch")
        result = batch[0]
        record.update(scope="native-integer-batch", owners=result["owners"], result=result,
                      price=dict(raw_peer_bytes=result["raw_peer_bytes"], rounds=result["rounds"],
                                 bytes_per_request=result["raw_peer_bytes"] / result["batch"]))
    else:
        record["scope"] = "diagnostic-only"
        record["note"] = "Completed functional/profile run; no primitive or fitted-model price."
    return record


def main(args):
    root, cost_path, server_path, gate_path = map(Path, args)
    records = [read_record(p) for p in sorted(root.glob("native-g-*/resources.json"))]
    costs = json.loads(cost_path.read_text())
    costs["step_g_records"] = records
    lines = []
    for key, value in costs.items():
        encoded = ("[\n" + ",\n".join("    " + json.dumps(v, separators=(",", ":")) for v in value) + "\n  ]") if isinstance(value, list) and value else json.dumps(value, separators=(",", ":"))
        lines.append("  " + json.dumps(key) + ": " + encoded)
    cost_path.write_text("{\n" + ",\n".join(lines) + "\n}\n")
    server_path.write_text(json.dumps(dict(scope="step-G native observations; no production accepted case", records=records), indent=2) + "\n")
    heading = "## Step G scale calibration and family kernels"
    gate = gate_path.read_text().split(heading)[0].rstrip()
    lines = [heading, "", "All n=100,000 gate decisions remain undecided. These observations cannot be extrapolated to that gate.",
             "Conditional likelihood kernels are separate from fitted models. Incomplete runs have no price.",
             "Native bytes exclude production admission/entry and DSI encoding. Dealer rows also exclude real engine preprocessing.",
             "Only the GEE scale fit includes the protected influence guard. No new production family is admitted.", "",
             "| Trial | Status | Scope / preprocessing | CPUs | Native GB | Wall s | CPU s | Peak MB |",
             "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for r in records:
        price = r["price"] or {}
        size = price.get("native_serialized_bytes", price.get("raw_peer_bytes"))
        size = "unknown" if size is None else f"{size/1e9:.3f}"
        backend = price.get("preprocessing", "unpriced")
        if isinstance(backend, dict):
            backend = backend["backend"]
        scope = r["scope"] + " / " + backend
        lines.append(f'| {r["id"]} | {r["status"]} | {scope} | {r["workers"]} | {size} | {r["wall_seconds"]:.2f} | {r["core_seconds"]:.2f} | {r["peak_rss_bytes"]/1e6:.1f} |')
    gate_path.write_text(gate + "\n\n" + "\n".join(lines) + "\n")
    print(f"Imported {len(records)} step-G observations; {sum(r['price'] is not None for r in records)} completed native prices.")


if __name__ == "__main__":
    main(sys.argv[1:])
