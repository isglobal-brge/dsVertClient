"""Bound one test/benchmark command; retain censored points without extrapolation.

Usage: python3 tests/p5-run.py OUTPUT_DIRECTORY -- command arguments...
The caller supplies installed-package paths through the environment.
"""
import json
import hashlib
import os
import platform
from pathlib import Path
import resource
import signal
import subprocess
import sys
import time

root = Path(sys.argv[1])
root.mkdir(parents=True, exist_ok=False)
command = sys.argv[3:]
if sys.argv[2] != "--" or not command:
    raise SystemExit("expected OUTPUT_DIRECTORY -- command")
actual_command = command.copy()
script_sha256 = None
if len(command) > 1 and Path(command[0]).name == "Rscript" and Path(command[1]).is_file():
    # R reads subsequent expressions lazily. Snapshot the harness so source
    # edits during a long primitive cannot alter the command being measured.
    script = Path(command[1]).read_bytes()
    script_sha256 = hashlib.sha256(script).hexdigest()
    snapshot = root / "harness.R"
    snapshot.write_bytes(script)
    actual_command[1] = str(snapshot.resolve())
allowed = sorted(os.sched_getaffinity(0))
workers = int(os.environ.get("DSVERT_P5_WORKERS", "1"))
if workers not in (1, 2, 4) or workers > max(1, len(allowed) // 2):
    raise SystemExit("requested process-tree CPUs exceed the half-container budget")
affinity = allowed[:workers]
env = os.environ.copy()
for name in ("GOMAXPROCS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    env[name] = "1"
env["GOMAXPROCS"] = str(workers)
limit_seconds, limit_rss = 895, 2_000_000_000
before = resource.getrusage(resource.RUSAGE_CHILDREN)
start = time.monotonic()
peak = 0
status = "completed"
with (root / "run.log").open("w") as log:
    process = subprocess.Popen(["nice", "-n", "10", "taskset", "-c", ",".join(map(str, affinity)), *actual_command], env=env,
                               stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
    while process.poll() is None:
        snapshots = {}
        for path in Path("/proc").glob("[0-9]*/status"):
            try:
                fields = dict(line.split(":", 1) for line in path.read_text().splitlines() if ":" in line)
                snapshots[int(path.parent.name)] = (
                    int(fields["PPid"]), int(fields.get("VmRSS", "0 kB").split()[0]) * 1024)
            except (OSError, KeyError, ValueError):
                continue
        children = {process.pid}
        while True:
            expanded = children | {pid for pid, (parent, _) in snapshots.items() if parent in children}
            if expanded == children:
                break
            children = expanded
        peak = max(peak, sum(snapshots.get(pid, (0, 0))[1] for pid in children))
        if time.monotonic() - start >= limit_seconds:
            status = "censored-time"
        if peak > limit_rss:
            status = "censored-memory"
        if status != "completed":
            os.killpg(process.pid, signal.SIGKILL)
            process.wait()
            break
        time.sleep(.1)
after = resource.getrusage(resource.RUSAGE_CHILDREN)
if status == "completed" and process.returncode:
    status = "censored-time" if "P5_CENSORED_TIME:" in (root / "run.log").read_text() else "failed"
result = dict(status=status, exit_code=process.returncode, command=command, affinity=affinity, workers=workers,
              cpu_scope="whole process tree; each synthetic owner has one Go thread",
              machine=platform.machine(),kernel=platform.release(),available_cpus=len(allowed),
              nice=10,
              script_sha256=script_sha256,
              wall_seconds=time.monotonic() - start,
              core_seconds=after.ru_utime + after.ru_stime - before.ru_utime - before.ru_stime,
              peak_rss_bytes=peak, rss_sampling_seconds=.1,
              time_limit_seconds=limit_seconds, memory_limit_bytes=limit_rss)
(root / "resources.json").write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result), flush=True)
raise SystemExit(0 if status == "completed" else 1)
