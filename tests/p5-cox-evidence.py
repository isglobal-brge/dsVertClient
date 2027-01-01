"""Collect completed Cox fits and explicitly missing grid points, without extrapolation.

Usage: python3 tests/p5-cox-evidence.py RESULTS OUTPUT_JSON [ADDITIONAL_RESULTS ...]
"""
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
import sys

# Exact public certificates can exceed Python's default decimal-string limit.
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(1000000)

root, output = map(Path, sys.argv[1:3])
roots = [root, *map(Path, sys.argv[3:])]
forecast = {"breslow": 20, "efron": 25, "strata": 22, "start-stop": 35,
            "status": 35, "split": 60, "exact": [60, 80]}
completed = []
def resources_for(case, source):
    commands = list(source.glob(f"run-{case}-*"))
    resources = [json.loads((x / "resources.json").read_text()) for x in commands
                 if (x / "resources.json").exists()]
    return {
        "commands": len(commands),
        "complete_records": len(resources),
        "all_completed": bool(commands) and len(resources) == len(commands) and all(x["status"] == "completed" for x in resources),
        "no_recorded_failed_work": bool(resources) and all(x["status"] == "completed" for x in resources),
        "resource_gap": len(resources) != len(commands),
        "resource_note": "Observed resource totals only; missing watchdog records are never reconstructed" if len(resources) != len(commands) else "complete watchdog records",
        "statuses": [x["status"] for x in resources],
        "wall_seconds": sum(x["wall_seconds"] for x in resources),
        "core_seconds": sum(x["core_seconds"] for x in resources),
        "peak_rss_bytes": max((x["peak_rss_bytes"] for x in resources), default=0),
        "workers": sorted(set(x["workers"] for x in resources)),
    }

for path in sorted(p for source in roots for p in source.glob("*/comparison.json")):
    result = json.loads(path.read_text())
    actual = result.get("actual", {})
    record = {"case": path.parent.name, "collection": path.parent.parent.name, "status": result["status"],
              "artifact_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
              "resources": resources_for(path.parent.name, path.parent.parent)}
    state_path = path.parent / "state.json"
    stage_path = path.parent / "native-stage-identity.json"
    if stage_path.exists():
        record["final_stage_sha256"] = json.loads(stage_path.read_text())["stage"]
    refinements = 0
    if state_path.exists():
        state = json.loads(state_path.read_text())
        record["native_sha256"] = state["Binary"]
        record["canonical_input_sha256"] = state["Input"]
        refinements = state.get("Refinement", 0)
    if actual.get("completed") and actual.get("guard_integrated"):
        record.update({k: actual[k] for k in ("n", "p", "owners", "events", "ties", "price")})
        record.update(errors=result["errors"], whole_fit_certificate=actual["whole_fit_certificate"],
                      certificate_pass=actual["certificate"]["Pass"],
                      information_evaluations=max(actual["information_evaluations"], refinements+1),
                      precision_refinements=actual.get("precision_refinements", refinements),
                      final_chunks=actual["final_chunks"],
                      score_passes=len(actual["iterations"]),
                      fractional_bits=actual["share_layer"]["fraction"],
                      field_bits=actual["share_layer"]["field_bits"],
                      routing_ots=actual["routing_ots"], routes=actual["routes"])
        # Older pinned binaries did not instrument these counters. Preserve
        # that distinction instead of silently reporting zero for them.
        for key in ("sort_comparison_bits", "aggregate_decision_bits"):
            if key in actual:
                record[key] = actual[key]
        record["complete_numerical_check"] = (
            actual["whole_fit_certificate"] and actual["certificate"]["Pass"]
            and actual["certificate"]["Complete"]
            and not actual["production_release"] and actual["share_layer"]["slot_openings"] == 0
            and all(actual["gates"][g]["pass"] for g in ("initial", "final"))
            and all(math.isfinite(result["errors"][k]) and 0 <= result["errors"][k] < 1e-8
                    for k in ("coefficient", "se", "loglik"))
            and all(0 <= Fraction(actual["certificate"][k]) < Fraction(1, 100000000)
                    for k in ("Coefficient", "StandardError", "Objective")))
        record["absolute_likelihood_check"] = (
            0 <= result["errors"]["loglik"] < 1e-8 and
            0 <= Fraction(actual["certificate"]["Objective"]) < Fraction(1, 100000000))
    else:
        record["route"] = result.get("route")
    completed.append(record)
partial = []
inputs = {p.parent: p for source in roots for pattern in ("*/input.json.gz", "*/input.json") for p in source.glob(pattern)}
for path in sorted(inputs.values()):
    if (path.parent / "comparison.json").exists():
        continue
    record = {"case": path.parent.name, "collection": path.parent.parent.name, "status": "unfinished; not a fit price",
              "resources": resources_for(path.parent.name, path.parent.parent)}
    state_path = path.parent / "state.json"
    stage_path = path.parent / "native-stage-identity.json"
    if stage_path.exists():
        record["final_stage_sha256"] = json.loads(stage_path.read_text())["stage"]
    if state_path.exists():
        state = json.loads(state_path.read_text())
        record.update(native_sha256=state["Binary"], canonical_input_sha256=state["Input"],
                      completed_score_passes=state["Pass"], final_rows=state["FinalRow"],
                      completed_share_payload_bytes=state["Cost"]["native_payload_bytes"],
                      completed_share_rounds=state["Cost"]["scheduled_rounds"],
                      completed_native_seconds=state["Seconds"])
    partial.append(record)
grid = []
for n in (1000, 10000, 100000):
    for owners in (2, 3):
        for variant in forecast:
            case = f"{variant}-{owners}-{n}-20"
            found = next((x for x in completed if x["case"] == case and "price" in x
                          and x.get("absolute_likelihood_check") and x.get("complete_numerical_check")
                          and x["resources"]["no_recorded_failed_work"]), None)
            row = {"case": case, "n": n, "p": 20, "owners": owners, "events": n//10,
                   "status": ("completed native price; resource record gap" if found["resources"]["resource_gap"] else "completed") if found else "not measured as a complete guarded fit"}
            unfinished = next((x for x in partial if x["case"] == case), None)
            if unfinished:
                row["attempt_statuses"] = unfinished["resources"]["statuses"]
                if "completed_share_payload_bytes" in unfinished:
                    row["checkpointed_share_GB"] = unfinished["completed_share_payload_bytes"] / 1e9
                    row["checkpoint_note"] = "completed share work only; excludes guards and unsaved work; not a full-fit price"
            if n == 100000:
                row["design_two_owner_forecast_GB"] = forecast[variant]
                interval = forecast[variant] if isinstance(forecast[variant], list) else [forecast[variant]] * 2
                row["design_forecast_GB"] = interval if owners == 2 else [interval[0] * 3, interval[1] * 4]
                if owners == 3:
                    row["design_three_owner_multiplier"] = [3, 4]
                if row.get("checkpointed_share_GB", 0) > row["design_forecast_GB"][1]:
                    row["checkpointed_work_already_exceeds_forecast"] = True
            if found:
                row["resource_record_complete"] = found["resources"]["all_completed"]
                row["native_GB"] = found["price"]["native_payload_bytes"] / 1e9
                row["scheduled_rounds"] = found["price"]["scheduled_rounds"]
                if n == 100000 and owners == 2 and isinstance(forecast[variant], int):
                    row["ratio_to_forecast"] = row["native_GB"] / forecast[variant]
                elif n == 100000:
                    low, high = row["design_forecast_GB"]
                    row["ratio_to_forecast_range"] = [row["native_GB"] / high, row["native_GB"] / low]
            grid.append(row)
result = {"production_release": False, "outside_review": "S3 remains open",
          "completed_and_retained_engine_cases": completed, "price_grid": grid,
          "unfinished_cases": partial,
          "measurement_scope": "native payloads and scheduled rounds, both exact joint guards; no fit extrapolations"}
output.write_text(json.dumps(result, indent=2) + "\n")
