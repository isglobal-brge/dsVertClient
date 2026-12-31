"""Import completed Q component evidence without treating it as fitted-model evidence.

Usage: python3 tests/p5-q-evidence.py SCRATCH OUTPUT
Only the named suite checkpoints, primitive price file and resource summaries
are imported. Commands and local paths are deliberately excluded.
"""
import hashlib
import json
from pathlib import Path
import sys

root, output = map(Path, sys.argv[1:3])
comparisons = []
for suite in ("suite-a", "suite-b"):
    for path in (root / suite).glob("*/completed.json"):
        data = json.loads(path.read_text())
        if data["comparison"]["scope"] != "supplied-parameter totals only; not a fitted model":
            raise SystemExit("unexpected evidence scope")
        if data["comparison"]["measurement"]["slot_openings"] != 0:
            raise SystemExit("unexpected slot opening")
        comparisons.append(data)
comparisons.sort(key=lambda x: x["index"])
if [d["index"] for d in comparisons] != list(range(18)):
    raise SystemExit("incomplete or duplicate totals coverage")
superseded = []
for index in (0, 1, 2, 3, 4, 5, 6, 10, 11):
    replacement = json.loads((root / "corrections" / str(index) / "completed.json").read_text())
    if replacement["index"] != index or replacement["comparison"]["measurement"]["slot_openings"]:
        raise SystemExit("invalid corrected release evidence")
    superseded.append(comparisons[index])
    comparisons[index] = replacement
prices = json.loads((root / "product-prices.json").read_text())
if sorted((p["owners"], p["n"]) for p in prices) != [(o, n) for o in (2, 3) for n in (1000, 10000, 100000)]:
    raise SystemExit("incomplete primitive-price coverage")
resources = {}
keys = ("status", "exit_code", "wall_seconds", "core_seconds", "peak_rss_bytes",
        "workers", "affinity", "time_limit_seconds", "memory_limit_bytes", "watchdog_sha256")
for name in ("final-core", "suite-a-run", "suite-b-run", "corrections-run", "provenance-run", "product-price-run", "regression"):
    data = json.loads((root / name / "resources.json").read_text())
    if data["status"] != "completed" or data["peak_rss_bytes"] > 2_000_000_000 or data["wall_seconds"] > 900:
        raise SystemExit(f"resource gate did not complete: {name}")
    resources[name] = {k: data[k] for k in keys}
failed = []
for name in ("core-1", "gaussian-2-run", "gaussian-2-run2"):
    data = json.loads((root / name / "resources.json").read_text())
    failed.append({"attempt": name, **{k: data[k] for k in keys}})
result = {
    "status": "incomplete; no fitted-workload gate opens",
    "scope": "tests-only total evaluations and S2/S3 components",
    "whole_fit_certificate": False, "guard_integrated": False,
    "production_release": False, "completed_fit_prices": [],
    "price_binary_sha256": hashlib.sha256((root / "cross-release.test").read_bytes()).hexdigest(),
    "price_source_commit": "f6103df",
    "comparisons": comparisons, "product_prices": prices, "resources": resources,
    "superseded_comparisons": superseded,
    "retained_failed_diagnostics": failed,
    "importer_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    "limitations": ["No fitted geeglm/nnet comparisons or whole-fit certificates",
                    "No final-parameter guard integration",
                    "No n=100000,p=20 complete-fit price or forecast conclusion",
                    "Native payload only; no platform or envelope price",
                    "Shared host; exploratory single observations",
                    "suite-a binary is a superseded pre-commit snapshot; all its cases were repeated using an archived source commit",
                    "suite-b binary source is server commit a150ff8",
                    "corrected exits and primitive binary source is server commit f6103df"]}
output.write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps({"comparisons": len(comparisons), "primitive_prices": len(prices),
                  "status": result["status"]}))
