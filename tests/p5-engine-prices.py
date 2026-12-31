"""Import synthetic DSI measurements, excluding local paths and all material.

Usage: python3 tests/p5-engine-prices.py SCRATCH COST_JSON
These inclusive timings are diagnostics; no flattened fit price is invented.
"""
import hashlib
import json
from pathlib import Path
import statistics
import sys

root, target = map(Path, sys.argv[1:])
prices = json.loads(target.read_text())
records = []
previous = {r["id"]: r for r in prices.get("engine_records", [])}
for path in sorted(root.glob("bench-*/resources.json")):
    resource = json.loads(path.read_text())
    command = resource["command"]
    if len(command) < 7 or command[1] != "tests/p5-engine.R":
        continue
    result_path = path.parent / "fixture" / "measurement.json"
    result = json.loads(result_path.read_text()) if result_path.exists() else {}
    profile_path = path.parent / "profile.json"
    profile = json.loads(profile_path.read_text()) if profile_path.exists() else {}
    backend, owners, batch = command[4], int(command[2]), int(command[3])
    primitive = command[7] if len(command) > 7 else "product"
    change = int(command[8]) if len(command) > 8 else 0
    relay_profile = result.get("relay_profile", command[9] if len(command)>9 else "original")
    working_memory_bytes = result.get("working_memory_bytes", (int(command[10]) if len(command)>10 else 256)*2**20)
    if not Path(command[5]).exists():
        if path.parent.name not in previous:
            raise ValueError("missing binary and no preserved record")
        records.append(previous[path.parent.name])
        continue
    record = dict(id=path.parent.name, primitive=primitive, backend=backend,
                  owners=owners, batch=batch, status=resource["status"],
                  scope="strict-DSLite-test-workers", mode="inclusive",
                  binary_sha256=hashlib.sha256(Path(command[5]).read_bytes()).hexdigest(),
                  field_bits=result.get("field_bits",None if profile.get("field_profile")=="sized" else (521 if change else 256)), fraction=0 if primitive == "product" else (64 if change else 40),
                  denominator_change=change,
                  relay_profile=relay_profile, working_memory_bytes=working_memory_bytes,
                  mask_bits=64, check_bits=40, ot_bits=128,
                  workers=resource["workers"], affinity_cpus=len(resource["affinity"]),
                  affinity=resource["affinity"],
                  process_tree_wall_seconds=resource["wall_seconds"],
                  process_tree_core_seconds=resource["core_seconds"],
                  process_tree_peak_rss_bytes=resource["peak_rss_bytes"],
                  rss_sampling_seconds=resource["rss_sampling_seconds"])
    record["nice"] = resource.get("nice")
    record["script_sha256"] = resource.get("script_sha256")
    for field in ("cpu_scope", "machine", "kernel", "available_cpus", "contention", "observer", "watchdog_sha256",
                  "client_source_revision", "client_source_dirty", "native_toolchain"):
        record[field] = resource.get(field)
    record["version"] = record["binary_sha256"]
    record["bit_backend"] = result.get("bit_backend",profile.get("bit_backend","arithmetic"))
    if record["bit_backend"] != "arithmetic":
        record["version"] += "-" + record["bit_backend"]
    if result.get("field_profile") == "sized":
        record["version"] += "-p" + str(record["field_bits"])
    record["field_profile"] = result.get("field_profile",profile.get("field_profile","literal"))
    record["ot_padding_rows"] = 192 if "field_profile" in result else profile.get("ot_padding_rows",0)
    checkpoint = path.parent / "fixture" / "progress.json"
    if checkpoint.exists():
        record["last_checkpoint"] = json.loads(checkpoint.read_text())
    if result:
        phases = result["phases"]
        request = sum(p["request_bytes"] for p in phases.values())
        reply = sum(p["reply_bytes"] for p in phases.values())
        record.update(online_wall_seconds=result["wall_seconds"],
                      raw_payload_bytes=result["raw_payload_bytes"],
                      envelope_text_bytes=result["envelope_text_bytes"],
                      dsi_request_bytes=request, dsi_reply_bytes=reply,
                      relay_rounds=result["rounds"], messages=result["messages"],
                      phases=phases, excludes=result["excluded"],
                      seconds_per_unit=resource["core_seconds"] / batch,
                      wall_seconds_per_unit=result["wall_seconds"] / batch,
                      dsi_bytes_per_unit=(request + reply) / batch,
                      amortized_rounds_per_unit=result["rounds"] / batch)
        record["owner_backend_costs"] = result.get("owner_backend_costs")
        record["numerical_schedule"] = result.get("numerical_schedule")
        record["versions"] = result.get("versions")
        record["verification"] = result.get("verification", "integer products; binary64 numeric fixture checks plus exact library tests")
        record["reciprocal_stages"] = result.get("stages")
        if backend == "MASCOT" and primitive == "product":
            bits = record["field_bits"]
            byte_floor = owners * (owners - 1) * (4*128*bits + 9*bits**2) / 8 * 8/3
            if request + reply < batch * byte_floor:
                raise ValueError("measured DSI traffic contradicts the declared byte floor")
    if path.parent.name == "bench-c-product-literal-2-64-1":
        record["status"] = "harness-failure"
        record["reason"] = "fixture launch overlapped a binary rebuild; excluded because the executed binary identity is uncertain"
    # This point diagnosed the fixture pipe's partial-write handling. It is
    # retained as a harness failure and is never a unit-price observation.
    if path.parent.name == "bench-mascot-2-64-1":
        record["status"] = "harness-failure"
        record["reason"] = "local test-control pipe partial write; fixed before subsequent sessions"
    if path.parent.name in {
        f"bench-v11-product-dealer-{owners}-{batch}-w1-c0-rsingle-literal-1"
        for owners in (2, 3) for batch in (1024, 16384)
    }:
        record["status"] = "harness-failure"
        record["reason"] = "local dealer socket pathname exceeded the platform limit before online execution; later fixtures use the process temporary directory"
    if path.parent.name == "bench-v5-cold-mascot-3-1":
        record["status"] = "harness-failure-after-completed-engine"
        record["reason"] = "validated result saved, then R read a changed script tail; subsequent runs snapshot the harness"
        record["nice"] = "changed to 10 during the run"
    if path.parent.name == "bench-cold-mascot-2-1" or path.parent.name.startswith("bench-truncpr-dealer-"):
        record["wall_timing_note"] = "brief overlap with another one-core fixture; prefer core-seconds and later isolated trials"
    if record["status"] != "completed":
        record["cpu_accounting_note"] = "partial observation: stopped descendants may not have been reaped; not a completed CPU price"
    records.append(record)

for record in records:
    if record["status"] == "completed":
        record.setdefault("wall_seconds_per_unit", record["online_wall_seconds"] / record["batch"])
        record.setdefault("amortized_rounds_per_unit", record["relay_rounds"] / record["batch"])
summaries = []
keys = sorted({(r["primitive"], r["backend"], r["owners"], r["batch"], r["workers"],r["denominator_change"],r["relay_profile"],r["working_memory_bytes"],r["version"])
               for r in records if r["status"] == "completed"})
for primitive, backend, owners, batch, workers, change, relay_profile, working_memory_bytes, version in keys:
    trials = [r for r in records if r["status"] == "completed" and
              (r["primitive"], r["backend"], r["owners"], r["batch"], r["workers"],r["denominator_change"],r["relay_profile"],r["working_memory_bytes"],r["version"]) ==
              (primitive, backend, owners, batch, workers,change,relay_profile,working_memory_bytes,version)]
    summary = dict(primitive=primitive, backend=backend, owners=owners, batch=batch,
                   workers=workers, trials=len(trials), mode="inclusive",
                   field_bits=trials[0]["field_bits"],bit_backend=trials[0].get("bit_backend","arithmetic"),ot_padding_rows=trials[0].get("ot_padding_rows",0),scope="strict-DSLite-test-workers",denominator_change=change,relay_profile=relay_profile,working_memory_bytes=working_memory_bytes,version=version)
    for field in ("seconds_per_unit", "dsi_bytes_per_unit", "online_wall_seconds",
                  "relay_rounds", "wall_seconds_per_unit", "amortized_rounds_per_unit", "process_tree_peak_rss_bytes"):
        summary[field] = statistics.median(r[field] for r in trials)
    summaries.append(summary)
components = []
for r in records:
    if r["status"] == "completed" and r["primitive"] == "truncpr" and r["backend"] == "MASCOT" and r.get("bit_backend", "arithmetic") == "arithmetic" and r.get("owner_backend_costs"):
        detail = [owner["arithmetic-bits"] for owner in r["owner_backend_costs"].values()]
        units = {cost["Units"] for cost in detail}
        if len(units) != 1:
            raise ValueError("owner bit schedules differ")
        count = units.pop()
        data = [r["phases"][name] for name in ("triples", "arithmetic-bits")]
        components.append(dict(source=r["id"], version=r["version"], owners=r["owners"],
            primitive="arithmetic-bit", batch=count, workers=r["workers"], field_bits=r["field_bits"], relay_profile=r["relay_profile"], working_memory_bytes=r["working_memory_bytes"],
            mode="measured-component-not-flattened-fit-price", scope=r["scope"],
            dsi_bytes_per_unit=sum(p["request_bytes"]+p["reply_bytes"] for p in data)/count,
            client_method_core_seconds_per_unit=sum(p["client_core_seconds"] for p in data)/count,
            owner_core_seconds_per_unit=sum(x["CoreSeconds"] for x in detail)/count,
            idle_to_ready_seconds=max(x["WallSeconds"] for x in detail),
            complete_core_seconds_per_unit=None,raw_component_bytes=None,
            seed_setup="reused from the input-mask protocol",
            excludes=["R encoding outside aggregate invocation from component CPU", "component-specific raw payload attribution"],
            note="includes bit-square triples; not an edaBit price"))
    if r["status"] != "completed" or r["primitive"] != "product" or r["backend"] != "MASCOT":
        continue
    for phase, primitive, count in (("triples", "usable-triple", r["batch"]), ("input-masks", "input-mask", 2)):
        data = r["phases"][phase]
        costs = r.get("owner_backend_costs")
        label = "preprocess-ahead" if phase == "triples" else "input-mask"
        detail = [owner[label] for owner in costs.values()] if costs else []
        components.append(dict(source=r["id"], version=r["version"], owners=r["owners"],
            primitive=primitive, batch=count, workers=r["workers"], field_bits=r["field_bits"], relay_profile=r["relay_profile"], working_memory_bytes=r["working_memory_bytes"],
            mode="measured-component-not-flattened-fit-price", scope=r["scope"],
            dsi_bytes_per_unit=(data["request_bytes"]+data["reply_bytes"])/count,
            client_method_core_seconds_per_unit=data["client_core_seconds"]/count,
            owner_core_seconds_per_unit=sum(x["CoreSeconds"] for x in detail)/count if detail else None,
            idle_to_ready_seconds=max(x["WallSeconds"] for x in detail) if detail else None,
            complete_core_seconds_per_unit=None, raw_component_bytes=None,
            seed_setup="included" if phase == "triples" else "reused from triple generation",
            excludes=["R encoding outside aggregate invocation from component CPU", "component-specific raw payload attribution"]))
prices["schema_version"] = 2
prices["engine_records"] = records
prices["engine_summaries"] = summaries
prices["engine_components"] = components
stage_records = []
previous = {r["id"]: r for r in prices.get("engine_records", [])}
for r in records:
    if r["status"] != "completed" or r["primitive"] not in ("cold", "warm") or not r.get("reciprocal_stages"):
        continue
    costs = r.get("owner_backend_costs")
    if not costs or any("operation-cold" not in owner for owner in costs.values()):
        continue
    for name in ("cold", "warm"):
        key = "operation-"+name
        if any(key not in owner for owner in costs.values()):
            continue
        data = r["reciprocal_stages"][name]
        detail = [owner[key] for owner in costs.values()]
        stage_records.append(dict(source=r["id"], version=r["version"], owners=r["owners"],
            backend=r["backend"], fixture=r["primitive"], stage=name, count=r["batch"],
            denominator_change=r["denominator_change"], field_bits=r["field_bits"], fraction=r["fraction"],
            relay_profile=r["relay_profile"], working_memory_bytes=r["working_memory_bytes"],
            dsi_bytes=data["request_bytes"]+data["reply_bytes"],
            owner_core_seconds=sum(x["CoreSeconds"] for x in detail),
            max_owner_wall_seconds=max(x["WallSeconds"] for x in detail),
            client_method_core_seconds=data["client_core_seconds"],
            common_setup_and_release=r["reciprocal_stages"]["setup-release"],
            note="nested inclusive stage; do not add to primitive or preprocessing prices"))
prices["reciprocal_stage_records"] = stage_records
stage_summaries = []
stage_keys = sorted({(s["backend"],s["owners"],s["fixture"],s["stage"],s["denominator_change"],s["relay_profile"],s["working_memory_bytes"],s["version"]) for s in stage_records})
for backend,owners,fixture,stage,change,relay_profile,working_memory_bytes,version in stage_keys:
    trials = [s for s in stage_records if (s["backend"],s["owners"],s["fixture"],s["stage"],s["denominator_change"],s["relay_profile"],s["working_memory_bytes"],s["version"]) == (backend,owners,fixture,stage,change,relay_profile,working_memory_bytes,version)]
    result = dict(backend=backend,owners=owners,fixture=fixture,stage=stage,denominator_change=change,relay_profile=relay_profile,working_memory_bytes=working_memory_bytes,version=version,trials=len(trials))
    for field in ("dsi_bytes","owner_core_seconds","max_owner_wall_seconds","client_method_core_seconds"):
        result[field] = statistics.median(s[field] for s in trials)
    stage_summaries.append(result)
prices["reciprocal_stage_summaries"] = stage_summaries
prices["milestone_3b_complete"] = False
prices["milestone_4_complete"] = False
for missing in prices["unavailable_prices"]:
    missing["version"] = "draft2-partial"
    if missing["primitive"] == "edabit":
        missing["reason"] = "Tinier and conversions implemented; complete cold/amortized flattened DSI calibration unavailable"
    elif missing["primitive"] != "production_entry":
        missing["reason"] = "no separately calibrated flattened price; inclusive available profiles are in engine_records"
native_binary = []
previous_binary = {r["id"]: r for r in prices.get("native_binary_records", [])}
for path in sorted(root.glob("native-c-binary-*/resources.json")):
    resource = json.loads(path.read_text())
    if not Path(resource["command"][0]).exists():
        # Scratch binaries may be removed after their observations are committed.
        # Retain the recorded identity instead of rebuilding and relabelling it.
        if path.parent.name not in previous_binary:
            raise ValueError("missing native binary and no preserved record")
        native_binary.append(previous_binary[path.parent.name])
        continue
    log = (path.parent / "run.log").read_text()
    observations = [json.loads(line[len("P5_BINARY "):]) for line in log.splitlines() if line.startswith("P5_BINARY ")]
    for observation in observations:
        observation.update(id=path.parent.name,status=resource["status"],
            binary_sha256=hashlib.sha256(Path(resource["command"][0]).read_bytes()).hexdigest(),
            process_tree_core_seconds=resource["core_seconds"],process_tree_wall_seconds=resource["wall_seconds"],
            process_tree_peak_rss_bytes=resource["peak_rss_bytes"],affinity=resource["affinity"],
            cpu_scope="entire native process, including arithmetic session setup",contention=resource.get("contention"),
            check_bits=40,mask_bits=64,ot_bits=128)
        native_binary.append(observation)
prices["native_binary_records"] = native_binary
# Complete native batches are useful protocol measurements, but never DSI
# prices. Keep failed/censored batches without dividing their partial counters.
native_integer = []
for path in sorted(list(root.glob("native-d-*/resources.json")) + list(root.glob("native-e-*/resources.json")) + list(root.glob("native-f-*/resources.json"))):
    profile_path = path.parent / "profile.json"
    if not profile_path.exists():
        continue
    profile = json.loads(profile_path.read_text())
    if profile.get("measurement") != "integer-batch":
        continue
    resource = json.loads(path.read_text())
    log = (path.parent / "run.log").read_text()
    observations = [json.loads(line[len("P5_INTEGER_BATCH "):])
                    for line in log.splitlines()
                    if line.startswith("P5_INTEGER_BATCH ")]
    record = dict(id=path.parent.name, primitive=profile["primitive"], owners=profile["owners"],
                  batch=profile["batch"], bit_backend="edabits", scope="native-only",
                  status=resource["status"], runner_status=resource["status"],
                  exit_code=resource["exit_code"], mode="inclusive", field_bits=None,
                  binary_sha256=hashlib.sha256(Path(resource["command"][0]).read_bytes()).hexdigest(),
                  process_tree_wall_seconds=resource["wall_seconds"],
                  process_tree_core_seconds=resource["core_seconds"],
                  process_tree_peak_rss_bytes=resource["peak_rss_bytes"],
                  workers=resource["workers"], cpu_scope=resource["cpu_scope"],
                  affinity=resource["affinity"], contention=resource.get("contention"),
                  watchdog_sha256=resource.get("watchdog_sha256"),
                  mask_bits=64, check_bits=40, ot_bits=128, ot_padding_rows=192)
    if resource["status"] == "completed":
        if len(observations) != 1:
            raise ValueError("completed native integer batch has no unique observation")
        measured = observations[0]
        if any(measured[key] != record[key] for key in ("primitive", "owners", "batch")):
            raise ValueError("native integer measurement profile differs")
        record.update(measured)
        record["raw_bytes_per_unit"] = measured["raw_peer_bytes"] / record["batch"]
        record["wall_seconds_per_unit"] = measured["wall_seconds"] / record["batch"]
        record["core_seconds_per_unit"] = resource["core_seconds"] / record["batch"]
        record["amortized_rounds_per_unit"] = measured["rounds"] / record["batch"]
    if resource["status"] != "completed" and "MASCOT test stalled" in log:
        record["status"] = "censored-time"
        record["reason"] = "native fixture reached its explicit 870-second deadline"
    native_integer.append(record)
prices["native_integer_records"] = native_integer
lines = []
for key, value in prices.items():
    if isinstance(value, list) and value:
        encoded = "[\n" + ",\n".join("    " + json.dumps(v, separators=(",", ":")) for v in value) + "\n  ]"
    else:
        encoded = json.dumps(value, separators=(",", ":"))
    lines.append("  " + json.dumps(key) + ": " + encoded)
target.write_text("{\n" + ",\n".join(lines) + "\n}\n")
