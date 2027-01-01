"""Summarize completed and bounded share-fit observations without extrapolation.

Usage: python3 tests/p5-q2-evidence.py SCRATCH OUTPUT_JSON
Never promotes a continuation or a refused command to a complete-fit price.
"""
import hashlib
import json
from pathlib import Path
import sys

root, output = (Path(s) for s in sys.argv[1:])

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def resource_record(path):
    value = json.loads(path.read_text())
    # Commands contain machine-local scratch names, which are not evidence IDs.
    value.pop("command", None)
    value["record_sha256"] = sha(path)
    migration = path.parent / "cpu-migration.json"
    if migration.exists():
        value["affinity_transition"] = json.loads(migration.read_text())
        value["affinity_transition_sha256"] = sha(migration)
    cleanup = path.parent / "orphan-cleanup.json"
    if cleanup.exists():
        value["incomplete_failed_cpu_accounting"] = json.loads(cleanup.read_text())
        value["cleanup_record_sha256"] = sha(cleanup)
    return value

records = []
for folder in sorted((root / "qualified").glob("*")):
    manifest = json.loads((folder / "manifest.json").read_text())
    family, owners, n, p, classes, correlation = manifest["case"]
    record = dict(name=folder.name, family=family, owners=int(owners), n=int(n), p=int(p), classes=int(classes),
                  correlation=correlation, fingerprint=manifest, status="incomplete")
    attempts = sorted((root / "measure" / folder.name).glob("*/resources.json"))
    resources = [resource_record(path) for path in attempts]
    record["resources"] = dict(commands=len(resources),
        wall_scope="sum of measured command elapsed time; pauses between continuations excluded",
        wall_seconds=sum(x["wall_seconds"] for x in resources),
        core_seconds=sum(x["core_seconds"] for x in resources),
        core_seconds_complete=all("incomplete_failed_cpu_accounting" not in x for x in resources),
        peak_rss_bytes=max((x["peak_rss_bytes"] for x in resources), default=0),
        statuses=[x["status"] for x in resources],
        allocations=sorted({tuple(x["affinity"]) for x in resources} | {
            tuple(x["affinity_transition"]["continued_affinity"]) for x in resources
            if "affinity_transition" in x}),
        maximum_command_wall_seconds=max((x["wall_seconds"] for x in resources), default=0),
        records=resources,
        includes_reference_R_and_continuation_setup=True)
    complete, refuse = folder / "completed.json", folder / "refused.json"
    if complete.exists():
        data = json.loads(complete.read_text())
        value = data["comparison"]["actual"]
        errors = data["comparison"]["errors"]
        assert value["whole_fit_certificate"] and value["certificate"]["Complete"] and value["certificate"]["Pass"]
        assert value["guard_integrated"] and value["admitted"] and value["gates"]["initial"]["pass"] and value["gates"]["final"]["pass"]
        assert value["information_evaluations"] == 1 and value["share_layer"]["slot_openings"] == 0
        assert not value["production_release"]
        assert all(x["status"] == "completed" for x in resources), "failed work needs separate payload accounting"
        assert all(error < 1e-8 for name, error in errors.items() if name != "loglik")
        model = value["share_layer"]["cost"]["native_payload_bytes"]
        admission = value["gates"]["admission"]
        guard = value["gates"]["initial"]["measurement"]
        record.update(status="completed", input_sha256=data["input_sha256"], comparison_errors=errors,
                      reference_method=data["comparison"]["reference"].get("method",
                          "nnet::multinom" if family == "multinomial" else "geepack::geeglm"),
                      certificate=value["certificate"], share_layer=value["share_layer"], gates=value["gates"],
                      optimization_score_passes=len(value["iterations"]), certificate_score_probes=value.get("certificate_score_probes",0),
                      information_evaluations=value["information_evaluations"],
                      information_chunks=value.get("information_chunks", 1), fraction_refinements=value["fraction_refinements"],
                      native_model_seconds=value["seconds"], model_native_payload_bytes=model)
        admission_bytes = admission["share_layer"]["cost"]["native_payload_bytes"] + admission["circuit"]["native_payload_bytes"]
        guard_bytes = guard["arithmetic"]["native_payload_bytes"] + sum(x["native_payload_bytes"] for x in guard["circuits"])
        complete_rounds = (value["share_layer"]["cost"]["scheduled_rounds"]
            + admission["share_layer"]["cost"]["scheduled_rounds"]
            + admission["circuit"]["scheduled_rounds"]
            + guard["arithmetic"]["scheduled_rounds"]
            + sum(x["scheduled_rounds"] for x in guard["circuits"]))
        record.update(admission_native_payload_bytes=admission_bytes, guard_native_payload_bytes=guard_bytes,
                      complete_native_payload_bytes=model+admission_bytes+guard_bytes,
                      two_relay_legs_bytes=2*(model+admission_bytes+guard_bytes),
                      complete_scheduled_rounds=complete_rounds,
                      final_guard_reuses_initial=value["gates"]["final"].get("reused_initial_guard", False))
        record["completed_record_sha256"] = hashlib.sha256(complete.read_bytes()).hexdigest()
    elif refuse.exists():
        record.update(status="refused", refusal=json.loads(refuse.read_text())["refusal"])
    else:
        state = folder / "fixture/state.json"
        if state.exists():
            value = json.loads(state.read_text())
            record["partial"] = dict(passes=value["Pass"], refinement=value["Refinement"],
                native_model_seconds=value["Seconds"], cost=value["Cost"],
                final_stage=value["Final"] is not None, complete_fit_price=False,
                payload_scope="completed checkpoints only; failed-attempt payload may be unavailable")
        comparison = folder / "fixture/comparison.json"
        if comparison.exists():
            data = json.loads(comparison.read_text())
            record["failed_comparison"] = dict(errors=data["errors"],
                reference_method=data["reference"].get("method", "nnet::multinom" if family=="multinomial" else "geepack::geeglm"),
                whole_certificate_pass=data["actual"]["certificate"]["Pass"], record_sha256=sha(comparison))
        native_log = folder / "fixture/native.log"
        if native_log.exists():
            refusal_lines = [line.strip() for line in native_log.read_text().splitlines()
                             if "continued final certificate refused:" in line]
            if refusal_lines:
                record.update(status="numerical refusal", numerical_refusal=refusal_lines[-1],
                              native_log_sha256=sha(native_log), complete_fit_price=False)
    if (folder / "superseded.json").exists():
        record["status"] = "superseded incomplete observation"
        record["superseded"] = json.loads((folder / "superseded.json").read_text())
    archive = folder / "archive-index.json"
    if archive.exists():
        record["lossless_artifact_archives"] = json.loads(archive.read_text())
    records.append(record)
result = dict(scope="tests-only whole share-layer fit evidence; incomplete work is not a price", production_release=False,
              payload_scope="native serialized payload; two relay legs double native bytes before envelopes",
              outside_review="all five Part 1 section 1.7 items remain pending", cases=records)
for name in ("binaries", "versions", "validation"):
    path = root / (name+".json")
    if path.exists():
        result[name] = json.loads(path.read_text())
prices = [x for x in records if x["status"] == "completed" and x["p"] == 20 and x["n"] in (1000, 10000, 100000)]
result["complete_fit_prices"] = [dict(name=x["name"], family=x["family"], owners=x["owners"],
    n=x["n"], p=x["p"], classes=x["classes"], correlation=x["correlation"],
    model_native_GB=x["model_native_payload_bytes"]/1e9,
    complete_native_GB=x["complete_native_payload_bytes"]/1e9,
    two_relay_legs_GB=x["two_relay_legs_bytes"]/1e9,
    wall_seconds=x["resources"]["wall_seconds"], core_seconds=x["resources"]["core_seconds"],
    peak_rss_bytes=x["resources"]["peak_rss_bytes"], score_passes=x["optimization_score_passes"],
    certificate_score_probes=x["certificate_score_probes"], information_chunks=x["information_chunks"],
    scheduled_complete_rounds=x["complete_scheduled_rounds"],
    scheduled_model_rounds=x["share_layer"]["cost"]["scheduled_rounds"])
    for x in prices]
result["forecast"] = dict(scope="two-owner n=100000,p=20 model traffic; admission and H8 are additional",
    gaussian_GEE_native_GB=[2, 8], multinomial_K4_native_GB=[10, 15],
    measurement_scope="bounded complete fits include repeated native session setup and recomputation across public continuations",
    measured_comparisons=[dict(name=x["name"], model_native_GB=x["model_native_payload_bytes"]/1e9,
        measured_score_passes=x["optimization_score_passes"],
        forecast_score_passes=6 if x["family"]=="gaussian" else 7,
        information_chunks=x["information_chunks"],
        ratio_to_forecast_upper=x["model_native_payload_bytes"]/1e9/(8 if x["family"]=="gaussian" else 15))
        for x in prices if x["n"]==100000 and x["owners"]==2])
output.parent.mkdir(parents=True, exist_ok=True)
output.write_text(json.dumps(result, indent=2)+"\n")
print("recorded", len(records), "cases;", sum(x["status"]=="completed" for x in records), "completed")
