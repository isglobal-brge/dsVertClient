"""Import partial draft-2 evidence, never qualifying an end-to-end guard.

Usage: python3 tests/p5-n-evidence.py SCRATCH SERVER_REPOSITORY OUTPUT_JSON
Commands and local paths stay in scratch. No model or arithmetic cost is inferred
from an H6 component measurement.
"""
import hashlib
import json
from pathlib import Path
import sys


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def resources(root, completed=True):
    raw = json.loads((root / "resources.json").read_text())
    if completed and raw["status"] != "completed":
        raise ValueError(f"not completed: {root.name}")
    if raw["workers"] != 1 or raw["nice"] != 10 or raw["wall_seconds"] >= 900:
        raise ValueError("command does not satisfy the execution rules")
    if completed and raw["peak_rss_bytes"] > 2_000_000_000:
        raise ValueError("memory budget exceeded")
    keys = ("status", "exit_code", "wall_seconds", "core_seconds", "peak_rss_bytes",
            "workers", "nice", "affinity", "contention", "watchdog_sha256", "script_sha256")
    return {k: raw[k] for k in keys}


def main(scratch, server, output):
    client = Path(__file__).resolve().parents[1]
    old = json.loads((server / "inst/docs/p5-m-results.json").read_text())
    def key(row):
        return tuple(row[k] for k in ("owners", "n", "p", "design", "rho"))
    old_rows = {key(r): r for r in old["false_refusals"]}
    rates, runs = [], []
    for owners in (2, 3):
        for n in (300, 1000, 10000):
            root = scratch / f"n-refusals-{owners}-{n}"
            data = json.loads((root / "refusals.json").read_text())
            if data["reps"] != 200 or data["steps"] != 40 or len(data["results"]) != 42:
                raise ValueError("incomplete numerical grid")
            for row in data["results"]:
                prior = old_rows[key(row)]
                # This detects changed draws, family/owner splits or comparator.
                for field in ("exact_joint_pass", "layer_one_refused"):
                    if row[field] != prior[field]:
                        raise ValueError("step-M denominator or layer-one result changed")
                if row["unexpected_passes"] != 0:
                    raise ValueError("unexpected numerical pass")
                row["superseded_M_false_refusals"] = prior["false_refusals"]
                rates.append(row)
            runs.append({"fixture": root.name, "resources": resources(root),
                         "result_sha256": sha(root / "refusals.json")})
    native = []
    for owners in (2, 3):
        root = scratch / f"n-fixtures-{owners}-bounded"
        result = json.loads((root / "fixture/fixtures.json").read_text())
        if result["checks"] != 11 or result["owners"] != owners:
            raise ValueError("incomplete H6 fixtures")
        for row in result["results"]:
            if row["protected_arithmetic"] or row["production_release"] or row["output_bits"] != 1:
                raise ValueError("incorrect component scope")
        native.append({"fixture": root.name, "resources": resources(root), "result": result,
                       "input_sha256": sha(root / "fixture/input.json"),
                       "output_sha256": sha(root / "fixture/output.json")})
    prices = []
    for owners in (2, 3):
        for n in (10000, 30560):
            root = scratch / f"n-price-{owners}-{n}-bounded"
            line, = [line for line in (root / "run.log").read_text().splitlines()
                     if line.startswith("P5_GUARD_COMPONENT ")]
            result = json.loads(line.split(" ", 1)[1])
            if result["protected_arithmetic"] or result["n"] != n or result["owners"] != owners:
                raise ValueError("price scope mismatch")
            prices.append({"fixture": root.name, "resources": resources(root), "result": result})
    checks = []
    for name in ("n-build-bounded", "n-circuit-bounded", "n-vet-bounded", "n-production-compile", "n-isolation"):
        root = scratch / name
        checks.append({"fixture": name, "resources": resources(root), "log_sha256": sha(root / "run.log")})
    sources = {
        "dsVert": (server, ["tests/p5/exact-guard-reference.R", "tests/p5/exact-guard-refusals.R",
                            "tests/p5/test-exact-guard.R", "inst/dsvert-mpc/internal/guard/circuit_test.go",
                            "inst/dsvert-mpc/internal/ot/api.go", "bench/leverage/refusals.R"]),
        "dsVertClient": (client, ["tests/p5-n-evidence.py", "tests/p5-run.py", "tests/p5-m-isolation.R"])}
    qualified = {r["fixture"] for r in runs + native + prices + checks}
    diagnostics = []
    for path in sorted(scratch.glob("n-*/resources.json")):
        if path.parent.name not in qualified:
            log = path.parent / "run.log"
            scope = ("expected public allocation-preflight refusal" if "component memory preflight:" in log.read_text()
                     else "superseded diagnostic; not qualified current evidence")
            diagnostics.append({"fixture": path.parent.name, "scope": scope,
                                "resources": resources(path.parent, False), "log_sha256": sha(log)})
    ledger = {
        "status": "partial; arithmetic specification and implementation pending",
        "production_release": False, "protected_H3_H5": False,
        "H6_scope": "actual half-gates, checked padded OT, observer-supplied shares, final third-owner split",
        "missing": ["protected Newton-Schulz and its three-owner local truncation",
                    "H4-H5 reused encrypted uploads, per-slot masks and flooding",
                    "whole-computation rounding and truncation failure budget",
                    "complete guard bytes, rounds, runtime and largest feasible n"],
        "designs_per_roster": 12600, "band_evaluations_per_roster": 25200,
        "false_refusal_scope": "plain R; supplied illustrative delta 2^-12, not a certified protocol bound",
        "false_refusals": rates, "numerical_runs": runs, "H6_fixtures": native,
        "H6_component_prices": prices, "complete_guard_prices": None,
        "checks": checks, "diagnostics": diagnostics,
        "binary_sha256": sha(scratch / "p5-n-bounded.test"),
        "source_sha256": {f"{repo}/{name}": sha(base / name)
                          for repo, (base, names) in sources.items() for name in names}}
    data = json.dumps(ledger, indent=2, allow_nan=False) + "\n"
    if "/workspace/" in data:
        raise ValueError("local path in committed evidence")
    output.write_text(data)
    print("Imported 25,200 numerical designs and H6 component evidence; complete guard remains pending.")


if __name__ == "__main__":
    main(*(Path(x).resolve() for x in sys.argv[1:]))
