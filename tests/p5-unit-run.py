"""Advance a live whole-fit observation through one bounded command.

Usage: python3 tests/p5-unit-run.py SERVER NATIVE GUARD ROOT FAMILY OWNERS N P
FAMILY is gaussian, multinomial, or cox. Multinomial uses K=4; GEE uses
exchangeable clusters. Optional arguments are K and CORRELATION for GEE or
multinomial, or the existing VARIANT name for Cox (default breslow).
Invoke again while status is continuation. At most
two observations may be advanced concurrently by the caller.
"""
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import shutil
import signal
import resource
import sys
import time

server, binary, guard, root = (Path(s).resolve() for s in sys.argv[1:5])
family, owners, n, p = sys.argv[5:9]
classes = sys.argv[9] if len(sys.argv)>9 else "4"
correlation = sys.argv[10] if len(sys.argv)>10 else "exchangeable"
root.mkdir(parents=True, exist_ok=True)
if (root / "comparison.json").exists():
    print(json.dumps({"status": "completed", "case": root.name}))
    raise SystemExit(0)
wrapper = root / ".controller.py"
if not wrapper.exists():
    shutil.copy2(Path(__file__).with_name("p5-unit-native.py"), wrapper)
env = os.environ.copy()
env["DSVERT_UNIT_NATIVE"] = str(binary)
env["DSVERT_SCALE_GUARD_BINARY"] = str(guard)
env["GOMAXPROCS"] = "1"
if family in ("binomial", "poisson"):
    # Wider existing precision profiles need earlier garbage collection.
    env["DSVERT_UNIT_MEMORY_LIMIT"] = "900MiB"
if family == "cox" and int(n) >= 32768:
    # Separate R preparation/comparison from resident native work, so neither
    # process retains the other's large continuous design in its working set.
    env["DSVERT_UNIT_MEMORY_LIMIT"] = "900MiB"
    env["DSVERT_UNIT_PREPARE_ONLY"] = "1"
(root / "tmp").mkdir(mode=0o700, exist_ok=True)
env["TMPDIR"] = str(root / "tmp")
command_phase = "R"
if family == "cox":
    variant = sys.argv[9] if len(sys.argv)>9 else "breslow"
    harness = "tests/p5/cox-gaps.R" if variant in ("strata-owner", "efron-status", "exact-status") else "tests/p5/cox-scale.R"
    command = ["Rscript", harness, str(wrapper), str(guard), str(root), owners, n, p, variant]
    output = root / "native.json"
    finished = output.exists() and json.loads(output.read_text()).get("completed", False)
    if int(n) >= 32768 and (root / ".native-ready").exists() and not finished:
        source = root / "input.json"
        if not source.exists():
            raw = gzip.decompress((root / "input.json.gz").read_bytes())
            expected = json.loads((root / "inputs.json").read_text())["input.json"]
            if hashlib.sha256(raw).hexdigest() != expected["sha256"]:
                raise RuntimeError("archived native input changed")
            source.write_bytes(raw)
            del raw
        env.update({"DSVERT_COX_INPUT": str(source), "DSVERT_COX_OUTPUT": str(output),
                    "DSVERT_COX_STATE": str(root / "state.json"), "DSVERT_COX_PASSES": "2"})
        command = [sys.executable, str(wrapper), "-test.run=^TestCoxScaleFile$", "-test.v"]
        command_phase = "native"
else:
    command = ["Rscript", "tests/p5/test-scale-fit.R", str(wrapper), str(root), family, owners, n, p, classes, correlation]
def process_sample():
    processes = {}
    for path in Path("/proc").glob("[0-9]*/stat"):
        try:
            value = path.read_text().rsplit(")", 1)[1].split()
            processes[int(path.parent.name)] = (int(value[1]), int(value[21])*os.sysconf("SC_PAGE_SIZE"), value[19], value[0])
        except (OSError, ValueError, IndexError):
            pass
    keep = {os.getpid()}
    session = root / ".live/session.json"
    native = None
    if session.exists():
        native = json.loads(session.read_text())
        item = processes.get(native["pid"])
        if item and item[2] == native["start"]:
            keep.add(native["pid"])
        else:
            native = None
    while True:
        added = {pid for pid, value in processes.items() if value[0] in keep}
        if added <= keep:
            break
        keep |= added
    return sum(processes[pid][1] for pid in keep if pid in processes), native

attempt = len(list(root.glob("command-*.json")))
started = time.monotonic()
usage = resource.getrusage(resource.RUSAGE_CHILDREN)
cpu_before = usage.ru_utime + usage.ru_stime
peak = 0
failure = None
with (root / f"command-{attempt}.log").open("w") as log:
    process = subprocess.Popen(command, cwd=server, env=env, stdout=log, stderr=log, start_new_session=True)
    while process.poll() is None:
        rss, native = process_sample()
        peak = max(peak, rss)
        if rss > 2_000_000_000 or time.monotonic()-started > 875:
            failure = "memory budget" if rss > 2_000_000_000 else "command deadline"
            try:
                os.killpg(process.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            if native:
                try:
                    os.killpg(native["pid"], signal.SIGKILL)
                    native["status"] = "failed"
                    native["process_end"] = "stopped by whole-command watchdog"
                    (root / ".live/session.json").write_text(json.dumps(native, indent=2)+"\n")
                except ProcessLookupError:
                    pass
            break
        time.sleep(.2)
    code = process.wait()
usage = resource.getrusage(resource.RUSAGE_CHILDREN)
status = "failed" if code else "completed" if (root / "comparison.json").exists() else "continuation"
record = {"status": status, "returncode": code, "wall_seconds": time.monotonic()-started,
          "phase": command_phase,
          "R_and_controller_cpu_seconds": usage.ru_utime+usage.ru_stime-cpu_before,
          "sampled_process_tree_rss_bytes": peak, "failure": failure, "affinity": sorted(os.sched_getaffinity(0)),
          "cpu_scope": "R, guards and controller descendants; add resident native CPU once"}
(root / f"command-{attempt}.json").write_text(json.dumps(record, indent=2)+"\n")
# These deterministic synthetic requests are regenerated by the R harness.
# Retain a hashed, lossless archive after each bounded command.
archives = root / "inputs.json"
index = json.loads(archives.read_text()) if archives.exists() else {}
for name in ("input.json", "initial-input.json", "final-input.json"):
    source = root / name
    if source.exists():
        raw = source.read_bytes()
        target = source.with_suffix(source.suffix+".gz")
        with target.open("wb") as stream:
            with gzip.GzipFile(filename="", mode="wb", fileobj=stream, mtime=0) as zipped:
                zipped.write(raw)
        index[name] = {"sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}
        source.unlink()
archives.write_text(json.dumps(index, indent=2)+"\n")
print(json.dumps({"case": root.name, **record}), flush=True)
raise SystemExit(code)
