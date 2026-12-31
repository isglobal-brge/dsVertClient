"""Summarize completed and bounded share-fit observations without extrapolation.

Usage: python3 tests/p5-q2-evidence.py SCRATCH OUTPUT_JSON
Never promotes a continuation or a refused command to a complete-fit price.
"""
import hashlib
import json
from pathlib import Path
import sys

root, output = (Path(s) for s in sys.argv[1:])
records = []
for folder in sorted((root / "qualified").glob("*")):
    manifest = json.loads((folder / "manifest.json").read_text())
    family, owners, n, p, classes, correlation = manifest["case"]
    record = dict(family=family, owners=int(owners), n=int(n), p=int(p), classes=int(classes),
                  correlation=correlation, fingerprint=manifest, status="incomplete")
    attempts = sorted((root / "measure" / folder.name).glob("*/resources.json"))
    resources = [json.loads(path.read_text()) for path in attempts]
    record["resources"] = dict(commands=len(resources),
        wall_scope="sum of measured command elapsed time; pauses between continuations excluded",
        wall_seconds=sum(x["wall_seconds"] for x in resources),
        core_seconds=sum(x["core_seconds"] for x in resources),
        peak_rss_bytes=max((x["peak_rss_bytes"] for x in resources), default=0),
        statuses=[x["status"] for x in resources],
        allocations=sorted(set(tuple(x["affinity"]) for x in resources)),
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
        assert all(error < 1e-8 for name, error in errors.items() if name != "loglik")
        model = value["share_layer"]["cost"]["native_payload_bytes"]
        admission = value["gates"]["admission"]
        guard = value["gates"]["initial"]["measurement"]
        record.update(status="completed", input_sha256=data["input_sha256"], comparison_errors=errors,
                      certificate=value["certificate"], share_layer=value["share_layer"], gates=value["gates"],
                      optimization_score_passes=len(value["iterations"]), certificate_score_probes=value.get("certificate_score_probes",0),
                      information_evaluations=value["information_evaluations"],
                      information_chunks=value.get("information_chunks", 1), fraction_refinements=value["fraction_refinements"],
                      native_model_seconds=value["seconds"], model_native_payload_bytes=model)
        admission_bytes = admission["share_layer"]["cost"]["native_payload_bytes"] + admission["circuit"]["native_payload_bytes"]
        guard_bytes = guard["arithmetic"]["native_payload_bytes"] + sum(x["native_payload_bytes"] for x in guard["circuits"])
        record.update(admission_native_payload_bytes=admission_bytes, guard_native_payload_bytes=guard_bytes,
                      complete_native_payload_bytes=model+admission_bytes+guard_bytes,
                      two_relay_legs_bytes=2*(model+admission_bytes+guard_bytes),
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
    if (folder / "superseded.json").exists():
        record["status"] = "superseded incomplete observation"
        record["superseded"] = json.loads((folder / "superseded.json").read_text())
    records.append(record)
result = dict(scope="tests-only whole share-layer fit evidence; incomplete work is not a price", production_release=False,
              payload_scope="native serialized payload; two relay legs double native bytes before envelopes",
              outside_review="all five Part 1 section 1.7 items remain pending", cases=records)
output.parent.mkdir(parents=True, exist_ok=True)
output.write_text(json.dumps(result, indent=2)+"\n")
print("recorded", len(records), "cases;", sum(x["status"]=="completed" for x in records), "completed")
