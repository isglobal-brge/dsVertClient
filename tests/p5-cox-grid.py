"""Run one bounded continuation from the Cox price grid.

Usage: python3 tests/p5-cox-grid.py SERVER NATIVE GUARD RESULTS [--list]
Repeat this command to advance the grid. A failed/censored point is retained
and skipped; this command never retries it silently or extrapolates its price.
"""
import fcntl
import json
import os
from pathlib import Path
import subprocess
import sys

server, native, guard, root = map(lambda x: Path(x).resolve(), sys.argv[1:5])
listing = sys.argv[5:] == ["--list"]
if sys.argv[5:] and not listing:
    raise SystemExit("expected SERVER NATIVE GUARD RESULTS [--list]")
root.mkdir(parents=True, exist_ok=True)
variants = ("breslow", "efron", "strata", "start-stop", "status", "exact", "split")
pending = []
for n in (1000, 10000, 100000):
    for owners in (2, 3):
        for variant in variants:
            name = f"{variant}-{owners}-{n}-20"
            case = root / name
            if (case / "comparison.json").exists():
                continue
            records = sorted(root.glob(f"run-{name}-*/resources.json"))
            failures = [p for p in records if json.loads(p.read_text())["status"] != "completed"]
            if failures:
                continue
            # A resource record is written only after its bounded command ends.
            # Skip active cases without taking their lock away from the runner.
            handle = (root / f".{name}.lock").open("a")
            try:
                fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                handle.close()
                continue
            handle.close()
            pending.append((n, owners, variant, name))
if listing:
    print(json.dumps({"pending": [x[3] for x in pending]}, indent=2))
    raise SystemExit(0)
if not pending:
    print(json.dumps({"status": "no runnable continuation; inspect completed and censored records"}))
    raise SystemExit(0)
n, owners, variant, name = pending[0]
env = os.environ.copy()
env["DSVERT_COX_PASSES"] = "1"
env["DSVERT_COX_FINAL_ROWS"] = str(5 if n == 1000 else 2 if n == 10000 else 1)
command = [sys.executable, str(Path(__file__).with_name("p5-cox-run.py")),
           str(server), str(native), str(guard), str(root), str(owners), str(n), "20", variant]
print(json.dumps({"case": name, "status": "starting one bounded continuation"}), flush=True)
result = subprocess.run(command, env=env, timeout=899)
raise SystemExit(result.returncode)
