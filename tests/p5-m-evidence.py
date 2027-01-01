"""Import step-M synthetic evidence without changing any production gate.

Usage: python3 tests/p5-m-evidence.py SCRATCH SERVER_REPOSITORY OUTPUT_JSON
Only final, completed fixtures qualify. Paths and command lines stay in scratch.
"""
import hashlib
import json
from pathlib import Path
import sys


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def resource(root):
    raw = json.loads((root / "resources.json").read_text())
    if (raw["status"] != "completed" or raw["workers"] != 1 or raw["nice"] != 10
            or raw["peak_rss_bytes"] > 2_000_000_000 or raw["wall_seconds"] >= 900):
        raise ValueError(f"unqualified bounded command: {root.name}")
    keep = ("status", "wall_seconds", "core_seconds", "peak_rss_bytes", "workers", "nice",
            "affinity", "contention", "watchdog_sha256", "script_sha256", "rss_sampling_seconds")
    return {k: raw[k] for k in keep if k in raw}


def native(root, kind, owners):
    result = json.loads((root / "fixture" / f"{kind}-results.json").read_text())
    original = json.loads((root / "fixture" / "output.json").read_text())
    # jsonlite's second serialization represents NULL as {}. Retain the
    # original native null/reply boundary and attach only the R oracle.
    compared = {r["name"]: r for r in result["results"]}
    if set(compared) != {r["name"] for r in original}:
        raise ValueError("native and R fixture sets differ")
    for row in original:
        reference = compared[row["name"]]
        if row["pass"] != reference["pass"]:
            raise ValueError("native and R decision records differ")
        if "reference" in reference:
            row["reference"] = reference["reference"]
    result["results"] = original
    resources = resource(root)
    if result["owners"] != owners or result["production_release"] is not False:
        raise ValueError("wrong fixture roster or release scope")
    if "\nPASS\n" not in (root / "fixture" / "native.log").read_text():
        raise ValueError("missing completed native test")
    for row in result["results"]:
        if row["production_release"] is not False or row["owners"] != owners:
            raise ValueError("fixture scope mismatch")
        if kind == "counts":
            if row["released_bits"] != 1 or row["owner_count_releases"] != 0:
                raise ValueError("counts reached owners")
            if not row["pass"] and row["client_counts"] is not None:
                raise ValueError("refused table reached the client")
        elif row["layer_one"]:
            if row["released_bits"] != 1 or row["owner_moment_releases"] != 0:
                raise ValueError("guard moments reached owners")
            if row["pass"] != row["reference"]["pass"] or row["final_pass"] != row["reference"]["final_pass"]:
                raise ValueError("native guard differs from R")
            if not row["final_pass"] and row["client_totals"] is not None:
                raise ValueError("guard or final band refusal released a total")
    if kind == "counts" and (result["R_comparisons"] != 85 or result["maximum_error"] > 1e-8
                              or result["dsbase_table_checks"] != 12 or result["dsbase_admission_checks"] != 6):
        raise ValueError("incomplete count or inference comparison")
    if kind == "guard" and result["checks"] != 20:
        raise ValueError("incomplete joint guard coverage")
    return {"fixture": root.name, "resources": resources, "result": result,
            "input_sha256": sha(root / "fixture" / "input.json"),
            "output_sha256": sha(root / "fixture" / "output.json"),
            "native_log_sha256": sha(root / "fixture" / "native.log")}


def main(scratch, server, output):
    client = Path(__file__).resolve().parents[1]
    records = [native(scratch / f"m-{kind}-{o}-{'wide' if kind == 'guard' else 'final'}", kind, o)
               for kind in ("counts", "guard") for o in (2, 3)]
    binary = sha(scratch / "p5-m-v3.test")
    if any(r["result"]["binary_sha256"] != binary for r in records):
        raise ValueError("final fixtures use different native executables")
    rates, measurements = [], []
    for owners in (2, 3):
        for n in (300, 1000, 10000):
            root = scratch / f"m-refusals-{owners}-{n}"
            data = json.loads((root / "refusals.json").read_text())
            if data["tau"] != .9 or data["k"] != 3 or data["reps"] != 200 or len(data["results"]) != 42:
                raise ValueError("incomplete layer-one family grid")
            for row in data["results"]:
                if row["n"] != n or row["owners"] != owners or row["unexpected_passes"] != 0:
                    raise ValueError("invalid refusal measurement")
            rates += data["results"]
            measurements.append({"fixture": root.name, "resources": resource(root),
                                 "result_sha256": sha(root / "refusals.json")})
    checks = []
    for name in ("m-boundaries-v2", "m-concurrent-v3", "m-integers", "m-compile", "m-vet"):
        root = scratch / name
        check = {"fixture": name, "resources": resource(root), "log_sha256": sha(root / "run.log")}
        command = json.loads((root / "resources.json").read_text())["command"]
        if command[0].endswith(".test"):
            check["binary_sha256"] = sha(Path(command[0]))
        checks.append(check)
    source_files = {
        "dsVert": (server, ["inst/dsvert-mpc/internal/mpc/hidden_counts_test.go",
                             "inst/dsvert-mpc/internal/mpc/joint_guard_test.go",
                             "tests/p5/joint-guard-reference.R", "tests/p5/joint-guard-refusals.R",
                             "tests/p5/test-joint-guard.R", "bench/leverage/refusals.R", "R/modelLeverage.R"]),
        "dsVertClient": (client, ["tests/p5-hidden-counts.R", "tests/p5-m-isolation.R", "R/tables.R"])}
    sources = {f"{repo}/{name}": sha(base / name) for repo, (base, names) in source_files.items() for name in names}
    qualified = {r["fixture"] for r in records + measurements + checks}
    diagnostics = []
    for path in sorted(scratch.glob("m-*/resources.json")):
        if path.parent.name in qualified:
            continue
        raw = json.loads(path.read_text())
        diagnostics.append({"fixture": path.parent.name, "status": raw["status"],
                            "wall_seconds": raw["wall_seconds"], "scope": "superseded diagnostic"})
    ledger = {"scope": "unregistered synthetic composition; entry and preprocessing use test dealers",
              "production_release": False, "piece_A": "deferred", "tau": "9/10",
              "binary_sha256": binary, "source_sha256": sources,
              "native": records, "checks": checks, "diagnostics": diagnostics,
              "false_refusal_scope": "plain R; same seven layer-one generators, total p split across owners; pooled QR comparator at same rho",
              "designs_per_roster": 12600, "band_evaluations_per_roster": 25200,
              "false_refusals": rates, "measurement_resources": measurements}
    encoded = json.dumps(ledger, indent=2, allow_nan=False) + "\n"
    if "/workspace/" in encoded:
        raise ValueError("local path in committed evidence")
    output.write_text(encoded)
    print("Qualified 36 count/admission fixtures, 40 guards, 170 R comparisons, and 25,200 designs.")


if __name__ == "__main__":
    main(*(Path(x).resolve() for x in sys.argv[1:]))
