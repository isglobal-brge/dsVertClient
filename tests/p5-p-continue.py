"""Resume fixed protected-guard jobs, checkpointing each completed native run.

Usage: python3 tests/p5-p-continue.py SERVER BINARY ROOT COUNT [PREFIX]
Run under tests/p5-run.py. ROOT/requests contains one JSON request per job.
A continuation never starts a job without enough of its 870-second allowance.
Only matching numerical decisions become completed evidence. No worker entry.
"""
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

server, binary, root = (Path(x).resolve() for x in sys.argv[1:4])
count = int(sys.argv[4])
prefix = sys.argv[5] if len(sys.argv) > 5 else "suite-"
records = root / "records"
records.mkdir(parents=True, exist_ok=True)
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
binary_hash = sha(binary)
sources = {str(p.relative_to(server)): sha(p) for pattern in (
    "inst/dsvert-mpc/internal/guard/*.go", "inst/dsvert-mpc/internal/cross/*.go",
    "inst/dsvert-mpc/internal/ot/*.go", "tests/p5/protected-guard*.R",
    "tests/p5/exact-guard-reference.R", "tests/p5/joint-guard-reference.R",
    "R/modelLeverage.R", "bench/leverage/refusals.R",
    "inst/dsvert-mpc/go.mod", "inst/dsvert-mpc/go.sum") for p in server.glob(pattern)}
start = time.monotonic()
completed = 0
previous = []
for request_path in sorted((root / "requests").glob(prefix + "*.json")):
    record_path = records / request_path.name
    if record_path.exists():
        saved = json.loads(record_path.read_text())
        if saved["binary_sha256"] != binary_hash or saved["source_sha256"] != sources:
            raise ValueError("completed evidence belongs to another implementation")
        previous.append(saved["wall_seconds"])
        continue
    if completed >= count:
        break
    remaining = 870 - (time.monotonic() - start)
    expected = max([120, *previous[-12:]]) * 1.25
    if completed and remaining < max(180, expected):
        break
    requests = json.loads(request_path.read_text())
    if len(requests) != 1:
        raise ValueError("one checkpoint per native execution")
    request = requests[0]
    output_path = root / (request_path.stem + "-output.json")
    env = dict(os.environ, DSVERT_GUARD_INPUT=str(request_path),
               DSVERT_GUARD_OUTPUT=str(output_path), GOMEMLIMIT="1450MiB")
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    begin = time.monotonic()
    timeout = int(min(850, remaining - 5))
    subprocess.run([str(binary), "-test.run=^TestGuardProtectedFile$", "-test.v",
                    f"-test.timeout={timeout}s"], cwd=server, env=env, check=True,
                   timeout=timeout + 2)
    result, = json.loads(output_path.read_text())
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    if result["name"] != request["Name"] or result["owners"] != request["Owners"]:
        raise ValueError("fixture identity differs")
    if result["production_release"] or (any(request["LocalPass"]) and not result["protected_arithmetic"]):
        raise ValueError("protected execution scope differs")
    if result["pass"] != request["NumericalPass"]:
        raise ValueError(f"protected / Step N decision mismatch: {request['Name']}")
    record = dict(id=request_path.stem, request={k: v for k, v in request.items() if k != "Z"},
                  result=result, binary_sha256=binary_hash, source_sha256=sources,
                  input_sha256=sha(request_path), wall_seconds=time.monotonic()-begin,
                  core_seconds=after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime,
                  numerical_agreement=True)
    temporary = record_path.with_suffix(".tmp")
    temporary.write_text(json.dumps(record, indent=2) + "\n")
    temporary.replace(record_path)
    output_path.unlink()
    completed += 1
    previous.append(record["wall_seconds"])
    print(f"CHECKPOINT {request_path.stem} {record['core_seconds']:.2f} CPU seconds", flush=True)
print(f"Completed {completed} new jobs; existing checkpoints retained.", flush=True)
