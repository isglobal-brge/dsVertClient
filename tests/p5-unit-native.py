#!/usr/bin/env python3
"""Bounded controller for one resident synthetic native fit.

Use this executable in place of the cross test binary in the existing R
harness, with DSVERT_UNIT_NATIVE naming that binary. Every invocation advances
one checkpoint, bounded to 860 seconds. A process loss refuses this session;
public-state restart prices belong in a fresh observation directory.
"""
import errno
import fcntl
import hashlib
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time


def write(path, value):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2) + "\n")
    temporary.replace(path)


def stats(pid):
    try:
        value = Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()
        return {"state": value[0], "start": value[19],
                "cpu": (int(value[11]) + int(value[12])) / os.sysconf("SC_CLK_TCK"),
                "rss": int(value[21]) * os.sysconf("SC_PAGE_SIZE")}
    except (OSError, ValueError):
        return None


def main():
    binary = Path(os.environ["DSVERT_UNIT_NATIVE"]).resolve()
    cox = "DSVERT_COX_INPUT" in os.environ
    prefix = "DSVERT_COX_" if cox else "DSVERT_SCALE_FIT_"
    source, output = (Path(os.environ[prefix + name]).resolve() for name in ("INPUT", "OUTPUT"))
    root = source.parent / ".live"
    root.mkdir(mode=0o700, exist_ok=True)
    lock = (root / "lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    identity = {"input": hashlib.sha256(source.read_bytes()).hexdigest(),
                "binary": hashlib.sha256(binary.read_bytes()).hexdigest(),
                "controller": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    record_path, checkpoint = root / "session.json", root / "checkpoint.json"
    control = root / "control"
    child = None
    before = 0
    if record_path.exists():
        record = json.loads(record_path.read_text())
        if record["identity"] != identity or record["status"] != "checkpoint":
            raise RuntimeError("live session identity or state changed")
        current = stats(record["pid"])
        if not current or current["start"] != record["start"] or current["state"] == "Z":
            raise RuntimeError("live session lost; no checkpoint replay was attempted")
        before = record["sequence"]
        deadline = time.monotonic() + 10
        while True:
            try:
                fd = os.open(control, os.O_WRONLY | os.O_NONBLOCK)
                break
            except OSError as error:
                if error.errno != errno.ENXIO or time.monotonic() >= deadline:
                    raise
                time.sleep(.01)
        try:
            os.write(fd, (str(before) + "\n").encode())
        finally:
            os.close(fd)
    else:
        if control.exists() or checkpoint.exists():
            raise RuntimeError("stale live session directory")
        os.mkfifo(control, 0o600)
        env = os.environ.copy()
        env["DSVERT_UNIT_CONTROL"] = str(control)
        env["GOMAXPROCS"] = "1"
        if "DSVERT_UNIT_MEMORY_LIMIT" in env:
            env["GOMEMLIMIT"] = env["DSVERT_UNIT_MEMORY_LIMIT"]
        arguments = [x for x in sys.argv[1:] if not x.startswith("-test.timeout=")]
        with (root / "native.log").open("ab") as log:
            child = subprocess.Popen([str(binary), *arguments, "-test.timeout=0"], env=env,
                                     stdin=subprocess.DEVNULL, stdout=log, stderr=log,
                                     start_new_session=True)
        current = stats(child.pid)
        record = {"identity": identity, "pid": child.pid, "start": current["start"],
                  "sequence": 0, "status": "running", "active_seconds": 0,
                  "peak_rss_bytes": 0, "cpu_seconds": 0}
        record["go_memory_limit"] = env.get("GOMEMLIMIT", "runtime default")
    record["status"] = "running"
    write(record_path, record)
    started = time.monotonic()
    try:
        while True:
            current = stats(record["pid"])
            if current:
                record["peak_rss_bytes"] = max(record["peak_rss_bytes"], current["rss"])
                record["cpu_seconds"] = max(record["cpu_seconds"], current["cpu"])
            if output.exists():
                result = json.loads(output.read_text())
                if result.get("whole_fit_certificate"):
                    record["status"] = "completed"
                    if child is not None:
                        if child.wait(timeout=10):
                            raise RuntimeError("native fit exited unsuccessfully")
                    else:
                        for _ in range(100):
                            ended = stats(record["pid"])
                            if not ended or ended["state"] == "Z":
                                break
                            time.sleep(.05)
                        else:
                            raise RuntimeError("native process did not exit after its result")
                    record["process_end"] = "waited for native exit"
                    break
            if checkpoint.exists():
                progress = json.loads(checkpoint.read_text())
                if progress["sequence"] > before:
                    record["sequence"] = progress["sequence"]
                    record["phase"] = progress["phase"]
                    record["status"] = "checkpoint"
                    write(output, progress)
                    break
            if not current or current["state"] == "Z":
                raise RuntimeError("native process ended before its next checkpoint")
            if current["rss"] > 1_800_000_000:
                raise RuntimeError("native RSS exceeded resident fixture budget")
            if time.monotonic() - started > 860:
                raise RuntimeError("bounded live command timed out")
            time.sleep(.1)
    except BaseException:
        current = stats(record["pid"])
        if current and current["start"] == record["start"]:
            os.killpg(record["pid"], signal.SIGKILL)
        if child is not None:
            child.wait(timeout=10)
        record["status"] = "failed"
        record["process_end"] = "stopped resident native process"
        raise
    finally:
        record["active_seconds"] += time.monotonic() - started
        write(record_path, record)
        if child is not None and child.poll() is not None:
            child.wait()


if __name__ == "__main__":
    main()
