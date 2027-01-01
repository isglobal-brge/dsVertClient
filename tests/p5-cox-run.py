"""One bounded Cox continuation; rerun until comparison.json is present.

Usage: python3 tests/p5-cox-run.py SERVER NATIVE GUARD RESULTS OWNERS N P VARIANT
Each process creates fresh cryptographic state. Only public iterates and
aggregate enclosures survive a continuation. Nothing is registered.
"""
import json
import fcntl
import hashlib
import os
from pathlib import Path
import subprocess
import sys

server, native, guard, results = map(lambda x: Path(x).resolve(), sys.argv[1:5])
owners, n, p, variant = sys.argv[5:9]
results.mkdir(parents=True, exist_ok=True)
case = results / f"{variant}-{owners}-{n}-{p}"
lock = (results / f".{case.name}.lock").open("a")
try:
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
except BlockingIOError:
    print(json.dumps({"case": case.name, "status": "continuation already running"}))
    raise SystemExit(75)
# Each command still gets one CPU. Spread independent cases over at most
# half the allowed CPUs; leave the first CPU to the concurrent engine job
# when the allocation permits it. The watchdog records the actual affinity.
allowed = sorted(os.sched_getaffinity(0))
pool = allowed[1:max(2, len(allowed)//2)] if len(allowed) >= 4 else allowed[:1]
slot = int.from_bytes(hashlib.sha256(case.name.encode()).digest()[:2], "big") % len(pool)
os.sched_setaffinity(0, {pool[slot]})
if (case / "comparison.json").exists():
    result = json.loads((case / "comparison.json").read_text())
    print(json.dumps({"case": case.name, "status": result["status"], "errors": result.get("errors")}))
    raise SystemExit(0)
run = len(list(results.glob(f"run-{case.name}-*")))
watchdog = Path(__file__).with_name("p5-run.py").resolve()
command = [sys.executable, str(watchdog), str(results / f"run-{case.name}-{run:04d}"), "--",
           "Rscript", "tests/p5/cox-scale.R", str(native), str(guard), str(case), owners, n, p, variant]
completed = subprocess.run(command, cwd=server, env=os.environ.copy(), timeout=899)
if completed.returncode:
    raise SystemExit(completed.returncode)
print(json.dumps({"case": case.name, "comparison_present": (case / "comparison.json").exists()}))
