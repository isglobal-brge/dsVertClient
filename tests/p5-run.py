"""Bound one test/benchmark command; retain censored points without extrapolation.

Usage: python3 tests/p5-run.py OUTPUT_DIRECTORY -- command arguments...
The caller supplies installed-package paths through the environment.
"""
import ctypes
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
watchdog_sha256 = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
if sys.argv[2] != "--" or not command:
    raise SystemExit("expected OUTPUT_DIRECTORY -- command")
revision = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True)
client_source_revision = revision.stdout.strip() if revision.returncode == 0 else None
client_source_dirty = None if client_source_revision is None else subprocess.run(
    ["git", "diff", "--quiet", "HEAD", "--"], capture_output=True).returncode != 0
native_toolchain = None
if len(command) > 5 and command[1] == "tests/p5-engine.R":
    # Test binaries do not carry a VCS revision. Keep their immutable SHA in
    # the price importer and record only the build information actually present.
    info = subprocess.run(["go", "version", "-m", command[5]], capture_output=True, text=True)
    if info.returncode == 0:
        lines = info.stdout.splitlines()
        native_toolchain = {"go": lines[0].rsplit(": ", 1)[-1]}
        for line in lines[1:]:
            fields = line.strip().split("\t")
            if len(fields) == 2 and fields[0] == "build" and "=" in fields[1]:
                key, value = fields[1].split("=", 1)
                if key in ("GOARCH", "GOOS", "GOAMD64", "CGO_ENABLED"):
                    native_toolchain[key] = value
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
# Keep the resource observer inside the same CPU allocation as the R/native
# tree. Its own accounting remains separate from the measured application.
os.sched_setaffinity(0, affinity)
def cpu_snapshot():
    # Public host counters describe contention; busy ticks include this job.
    counters = {}
    for line in Path("/proc/stat").read_text().splitlines():
        parts = line.split()
        if parts and parts[0] in {"cpu"} | {"cpu"+str(i) for i in affinity}:
            ticks = list(map(int, parts[1:9]))
            counters[parts[0]] = (sum(ticks), sum(ticks)-ticks[3]-ticks[4])
    return counters
host_before = cpu_snapshot()
load_before = os.getloadavg()
env = os.environ.copy()
for name in ("GOMAXPROCS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    env[name] = "1"
env["GOMAXPROCS"] = str(workers)
limit_seconds, limit_rss = float(os.environ.get("DSVERT_P5_LIMIT_SECONDS", "885")), 2_000_000_000
if not 0 < limit_seconds <= 885:
    raise SystemExit("benchmark time limit must be in (0,885]")
priority = int(os.environ.get("DSVERT_P5_NICE", "10"))
if not 0 <= priority <= 19:
    raise SystemExit("benchmark nice priority must be in [0,19]")
# R system2(timeout=...) can create a separate process group. Adopt orphaned
# descendants so watchdog termination and CPU accounting cover that group too.
if sys.platform == "linux":
    libc = ctypes.CDLL(None, use_errno=True)
    if libc.prctl(36, 1, 0, 0, 0) != 0:  # PR_SET_CHILD_SUBREAPER
        raise OSError(ctypes.get_errno(), "could not enable benchmark subreaper")
before = resource.getrusage(resource.RUSAGE_CHILDREN)
observer_before = resource.getrusage(resource.RUSAGE_SELF)
start = time.monotonic()
peak = 0
status = "completed"
def descendants():
    snapshots = {}
    for path in Path("/proc").glob("[0-9]*/status"):
        try:
            fields = dict(line.split(":", 1) for line in path.read_text().splitlines() if ":" in line)
            snapshots[int(path.parent.name)] = (
                int(fields["PPid"]), int(fields.get("VmRSS", "0 kB").split()[0]) * 1024)
        except (OSError, KeyError, ValueError):
            continue
    # Include children adopted by the subreaper after an intermediate parent
    # exits, even when they have their own process group.
    children = {os.getpid()}
    while True:
        expanded = children | {pid for pid, (parent, _) in snapshots.items() if parent in children}
        if expanded == children:
            break
        children = expanded
    children.remove(os.getpid())
    return children, sum(snapshots.get(pid, (0, 0))[1] for pid in children)

with (root / "run.log").open("w") as log:
    process = subprocess.Popen(["nice", "-n", str(priority), "taskset", "-c", ",".join(map(str, affinity)), *actual_command], env=env,
                               stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
    while process.poll() is None:
        children, rss = descendants()
        peak = max(peak, rss)
        if time.monotonic() - start >= limit_seconds:
            status = "censored-time"
        if peak > limit_rss:
            status = "censored-memory"
        if status != "completed":
            for pid in children:
                try:
                    os.kill(pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
            process.wait()
            break
        time.sleep(.1)
# A normal or failed top-level exit can still leave an adopted descendant.
# Stop and reap it before accounting or exiting the watchdog itself.
remaining, rss = descendants()
peak = max(peak, rss)
orphan_cleanup = bool(remaining)
if remaining and status == "completed":
    status = "failed-orphaned-child"
deadline = time.monotonic() + 5
while remaining and time.monotonic() < deadline:
    for pid in remaining:
        try:
            os.kill(pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
    while True:
        try:
            pid, _ = os.waitpid(-1, os.WNOHANG)
        except ChildProcessError:
            break
        if pid == 0:
            break
    remaining, _ = descendants()
    if remaining:
        time.sleep(.02)
if remaining:
    raise SystemExit("benchmark descendants could not be reaped")
after = resource.getrusage(resource.RUSAGE_CHILDREN)
observer_after = resource.getrusage(resource.RUSAGE_SELF)
host_after = cpu_snapshot()
busy_fraction = {}
for name, (total, busy) in host_after.items():
    previous_total, previous_busy = host_before[name]
    busy_fraction[name] = (busy-previous_busy)/max(1,total-previous_total)
if status == "completed" and process.returncode:
    status = "censored-time" if "P5_CENSORED_TIME:" in (root / "run.log").read_text() else "failed"
result = dict(status=status, exit_code=process.returncode, command=command, affinity=affinity, workers=workers,
              cpu_scope=f"whole process tree; shared CPU allocation; each Go process GOMAXPROCS={workers}",
              observer=dict(affinity=affinity, excluded_from_application_cpu_and_rss=True,
                  core_seconds=observer_after.ru_utime+observer_after.ru_stime-observer_before.ru_utime-observer_before.ru_stime),
              watchdog_sha256=watchdog_sha256,
              orphan_cleanup=orphan_cleanup,
              client_source_revision=client_source_revision,client_source_dirty=client_source_dirty,
              native_toolchain=native_toolchain,
              machine=platform.machine(),kernel=platform.release(),available_cpus=len(allowed),
              contention=dict(load_average_before=load_before, load_average_after=os.getloadavg(),
                  busy_fraction=busy_fraction, note="shared host; counters include this job and do not isolate competing work"),
              nice=priority,
              script_sha256=script_sha256,
              wall_seconds=time.monotonic() - start,
              core_seconds=after.ru_utime + after.ru_stime - before.ru_utime - before.ru_stime,
              peak_rss_bytes=peak, rss_sampling_seconds=.1,
              time_limit_seconds=limit_seconds, memory_limit_bytes=limit_rss)
(root / "resources.json").write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result), flush=True)
raise SystemExit(0 if status == "completed" else 1)
