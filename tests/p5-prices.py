"""Assemble supplemental native prices; never synthesize MPC/DSI prices.

Usage: python3 tests/p5-prices.py SCRATCH_DIRECTORY OUTPUT_JSON
"""
import hashlib
import json
from pathlib import Path
import statistics
import sys

root, target = map(Path, sys.argv[1:])
manifest = json.loads((root / "manifest.json").read_text())
rows, points = [], []
for path in sorted(root.glob("ot-*-w*")):
    resources = json.loads((path / "resources.json").read_text())
    point = {k: v for k, v in resources.items() if k != "command"}
    point["name"] = path.name
    points.append(point)
    for line in (path / "run.log").read_text().splitlines():
        if line.startswith("P5_PRICE "):
            row = json.loads(line[len("P5_PRICE "):])
            row["status"] = resources["status"]
            row["backend"] = "IKNP-KOS-labels"
            row["version"] = manifest["ot_benchmark_server_commit"]
            row["field_context_only"] = True
            row["log_sha256"] = hashlib.sha256((path / "run.log").read_bytes()).hexdigest()
            rows.append(row)
summaries = []
for owners in (2, 3):
    for batch in (1, 64, 1024, 16384):
        for workers in (1, 2):
            group = [r for r in rows if (r["owners"], r["batch"], r["workers"]) == (owners, batch, workers)
                     and r["status"] == "completed" and r["phase"] == "first-extension"]
            if len(group) != 3:
                continue
            median = lambda f: statistics.median(f(r) for r in group)
            summaries.append(dict(owners=owners, batch=batch, workers=workers, fresh_sessions=3,
                extension_core_seconds_per_label=median(lambda r: r["extension_core_seconds"] / r["units"]),
                extension_batch_wall_seconds=median(lambda r: r["extension_wall_seconds"]),
                base_ot_wall_seconds=median(lambda r: r["base_ot_wall_seconds"]),
                raw_extension_bytes_per_label=median(lambda r: r["raw_extension_bytes"] / r["units"])))
missing = []
for owners in (2, 3):
    for batch in (1, 64, 1024, 16384):
        for primitive in ("usable_triple", "bit", "input_mask", "edabit", "signed_truncation",
                          "comparison", "reciprocal_step", "complete_reciprocal", "dealer_entry", "production_entry"):
            missing.append(dict(primitive=primitive, owners=owners, batch=batch, backend="MASCOT",
                version="draft1-unimplemented", field_bits=256, fraction=40, width=None,
                status="unavailable", seconds=None, bytes=None, relay_rounds=None,
                reason="reviewer specification required" if primitive == "production_entry" else "not implemented or measured"))
artifact = dict(schema_version=1, milestone_3b_complete=False, environment=manifest,
    records=[], unavailable_prices=missing, native_kernel_prices=rows, native_summaries=summaries,
    process_points=points,
    limitations=["No MASCOT, edaBit, fixed-point or complete-fit price is inferred from OT labels.",
        "Raw bytes cover extension U/check only, excluding base-OT frames, application ciphertexts, authentication and both DSI legs.",
        "Field/fraction/mask/check fields identify the proposed MPC context; this kernel computes 128-bit labels only.",
        "Two-worker measurements are a supplemental bonus; the go/no-go gate remains on one core."])
target.parent.mkdir(parents=True, exist_ok=True)
encoded = []
for key, value in artifact.items():
    body = ("[\n" + ",\n".join("    " + json.dumps(row, separators=(",", ":")) for row in value)
            + "\n  ]") if isinstance(value, list) and value else json.dumps(value, separators=(",", ":"))
    encoded.append("  " + json.dumps(key) + ": " + body)
target.write_text("{\n" + ",\n".join(encoded) + "\n}\n")
print(json.dumps(summaries, indent=2))
