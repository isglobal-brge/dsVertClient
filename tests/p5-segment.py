"""Bound resident native benchmark segments; never serialize private state.

Usage: python3 tests/p5-segment.py start DIRECTORY -- COMMAND...
       python3 tests/p5-segment.py resume DIRECTORY
A segment pauses only at a native operation boundary. All owner sessions remain
resident. Sum active segment seconds/CPU, take maximum RSS, and use final native
traffic counters once. Only a completed R-validated result earns a fit price.
"""
import hashlib
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys
import time


def write(path, value):
    path.with_suffix(".tmp").write_text(json.dumps(value, indent=2)+"\n")
    path.with_suffix(".tmp").replace(path)


def snapshot(parent):
    all_processes = {}
    for path in Path("/proc").glob("[0-9]*/stat"):
        try:
            fields = path.read_text().rsplit(")", 1)[1].split()
            all_processes[int(path.parent.name)] = (
                int(fields[1]), sum(int(fields[i]) for i in (11, 12, 13, 14)),
                int(fields[21])*os.sysconf("SC_PAGE_SIZE"))
        except (OSError, ValueError, IndexError):
            pass
    tree = {parent}
    while True:
        expanded = tree | {pid for pid, row in all_processes.items() if row[0] in tree}
        if expanded == tree:
            break
        tree = expanded
    rows = [all_processes.get(pid, (0, 0, 0)) for pid in tree]
    return sum(row[1] for row in rows)/os.sysconf("SC_CLK_TCK"), sum(row[2] for row in rows)


def worker(root):
    job = json.loads((root/"job.json").read_text())
    start = time.monotonic()
    result = subprocess.run(job["actual_command"])
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    own = resource.getrusage(resource.RUSAGE_SELF)
    write(root/"exit.json", dict(exit_code=result.returncode, residence_seconds=time.monotonic()-start,
          core_seconds=usage.ru_utime+usage.ru_stime+own.ru_utime+own.ru_stime))


def main():
    mode, root = sys.argv[1], Path(sys.argv[2]).resolve()
    if mode == "--worker":
        worker(root)
        return
    if mode == "start":
        root.mkdir(parents=True, exist_ok=False)
        if sys.argv[3] != "--" or len(sys.argv) < 5:
            raise ValueError("expected -- COMMAND")
        command = sys.argv[4:]
        affinity = [min(os.sched_getaffinity(0))]
        os.sched_setaffinity(0, affinity)
        env = os.environ.copy()
        for name in ("GOMAXPROCS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
            env[name] = "1"
        env["DSVERT_P5_SEGMENT_ROOT"] = str(root)
        env["DSVERT_P5_SEGMENT_SECONDS"] = env.get("DSVERT_P5_SEGMENT_SECONDS", "540")
        if not 1 <= int(env["DSVERT_P5_SEGMENT_SECONDS"]) <= 600:
            raise ValueError("segment duration must be in [1,600]")
        actual = command.copy()
        if Path(command[0]).name == "Rscript":
            script = Path(command[1]).read_bytes()
            (root/"harness.R").write_bytes(script)
            actual[1] = str(root/"harness.R")
        job = dict(command=command, actual_command=actual, affinity=affinity,
                   binary_sha256=hashlib.sha256(Path(command[2]).read_bytes()).hexdigest(),
                   controller_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                   script_sha256=hashlib.sha256(Path(actual[1]).read_bytes()).hexdigest(),
                   nice=10, workers=1, last_segment=0, previous_cpu=0,
                   production_release=False, secret_state_saved=False)
        write(root/"job.json", job)
        with (root/"run.log").open("w") as log:
            process = subprocess.Popen(["nice", "-n", "10", sys.executable, str(Path(__file__).resolve()),
                          "--worker", str(root)], env=env, stdout=log, stderr=subprocess.STDOUT,
                          start_new_session=True)
        job["pid"] = process.pid
        write(root/"job.json", job)
    elif mode == "resume":
        job = json.loads((root/"job.json").read_text())
        if (root/"exit.json").exists():
            raise ValueError("resident benchmark has already exited")
        if hashlib.sha256(Path(job["command"][2]).read_bytes()).hexdigest() != job["binary_sha256"]:
            raise ValueError("benchmark binary changed")
        if hashlib.sha256(Path(__file__).read_bytes()).hexdigest() != job["controller_sha256"]:
            raise ValueError("segment controller changed")
        os.sched_setaffinity(0, job["affinity"])
        (root/f'resume-{job["last_segment"]}').touch(exist_ok=False)
        os.killpg(job["pid"], signal.SIGCONT)
    else:
        raise ValueError("expected start or resume")
    started = time.monotonic()
    peak = 0
    status = "running"
    while status == "running":
        cpu, rss = snapshot(job["pid"])
        peak = max(peak, rss)
        if (root/"exit.json").exists():
            final = json.loads((root/"exit.json").read_text())
            cpu = final["core_seconds"]
            status = "completed" if final["exit_code"] == 0 else "failed"
        elif (root/"paused.json").exists():
            paused = json.loads((root/"paused.json").read_text())
            if paused["segment"] > job["last_segment"]:
                os.killpg(job["pid"], signal.SIGSTOP)
                job["last_segment"] = paused["segment"]
                cpu, rss = snapshot(job["pid"])
                peak = max(peak, rss)
                status = "paused"
        if status == "running" and (time.monotonic()-started >= 870 or peak > 2_000_000_000):
            status = "censored-time" if peak <= 2_000_000_000 else "censored-memory"
            os.killpg(job["pid"], signal.SIGKILL)
        if status == "running":
            time.sleep(.1)
    segments = sorted(root.glob("segment-*.json"))
    record = dict(status=status, segment=len(segments)+1, wall_seconds=time.monotonic()-started,
                  core_seconds=max(0, cpu-job["previous_cpu"]), peak_rss_bytes=peak,
                  time_limit_seconds=870, memory_limit_bytes=2_000_000_000,
                  workers=1, affinity=job["affinity"], nice=job["nice"],
                  cpu_scope="resident R/native process tree; active segment; observer excluded",
                  private_state_serialized=False, completed_fit=status=="completed")
    write(root/f'segment-{len(segments)+1:03d}.json', record)
    job["previous_cpu"] = cpu
    write(root/"job.json", job)
    print(json.dumps(record), flush=True)
    if status not in ("completed", "paused"):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
