"""One bounded Cox continuation; rerun until comparison.json is present.

Usage: python3 tests/p5-cox-run.py SERVER NATIVE GUARD RESULTS OWNERS N P VARIANT
Set DSVERT_COX_HARNESS to tests/p5/cox-gaps.R for the step-B fixtures.
Each process creates fresh cryptographic state. Only public iterates and
aggregate enclosures survive a continuation. Nothing is registered.
"""
import json
import fcntl
import gzip
import hashlib
import math
import os
from pathlib import Path
from fractions import Fraction
import shutil
import subprocess
import sys
import time

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(1000000)

def checked_result(path):
    result = json.loads(path.read_text())
    actual = result.get("actual", {})
    if actual.get("completed"):
        # Cox requests an absolute likelihood comparison, in addition to the
        # package harness's general relative-objective check. The independent
        # collector repeats this check before recognizing any complete price.
        errors = result["errors"]
        if not all(math.isfinite(errors[k]) and 0 <= errors[k] < 1e-8
                   for k in ("coefficient", "se", "loglik")):
            raise SystemExit("Cox absolute R comparison failed")
        if not actual["guard_integrated"] or not actual["certificate"]["Pass"]:
            raise SystemExit("Cox complete certificate and final guard required")
        if not 0 <= Fraction(actual["certificate"]["Objective"]) < Fraction(1, 100000000):
            raise SystemExit("Cox absolute likelihood enclosure failed")
    return result

def archive_inputs(case):
    # The R harness regenerates its deterministic inputs on every invocation.
    # Keep every ended command input compactly, with its exact hash.
    manifest = case / "archived-inputs.json"
    records = json.loads(manifest.read_text()) if manifest.exists() else {}
    for name in ("input.json", "initial-input.json", "final-input.json"):
        source = case / name
        if not source.exists():
            continue
        digest = hashlib.sha256(source.read_bytes()).hexdigest()
        target = case / (name + ".gz")
        temporary = case / (name + ".gz.tmp")
        with source.open("rb") as incoming, temporary.open("wb") as raw:
            with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as compressed:
                shutil.copyfileobj(incoming, compressed)
        temporary.replace(target)
        records[name] = {"sha256": digest, "gzip_sha256": hashlib.sha256(target.read_bytes()).hexdigest()}
        manifest.write_text(json.dumps(records, indent=2) + "\n")
        source.unlink()

server, native, guard, results = map(lambda x: Path(x).resolve(), sys.argv[1:5])
owners, n, p, variant = sys.argv[5:9]
results.mkdir(parents=True, exist_ok=True)
temporary = results / "tmp"
temporary.mkdir(mode=0o700, exist_ok=True)
os.environ["TMPDIR"] = str(temporary)
case = results / f"{variant}-{owners}-{n}-{p}"
lock = (results / f".{case.name}.lock").open("a")
try:
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
except BlockingIOError:
    print(json.dumps({"case": case.name, "status": "continuation already running"}))
    raise SystemExit(75)
# A previous launcher may have lost its lock while R continued in its own
# process group. Inspect real R/native argv, never process-list text matches.
def active_cases():
    found = set()
    for path in Path("/proc").glob("[0-9]*/cmdline"):
        try:
            argv = path.read_bytes().decode().split("\0")
        except (OSError, UnicodeError):
            continue
        if not argv or Path(argv[0]).name not in {"R", "Rscript"}:
            continue
        for arg in argv[1:]:
            candidate = Path(arg)
            if candidate.parent.parent == results.parent and candidate.name.count("-") >= 3:
                found.add(str(candidate))
    return found

active = active_cases()
if str(case) in active:
    print(json.dumps({"case": case.name, "status": "inherited harness still running"}))
    raise SystemExit(75)
# Serialize admission, including launchers that have not started R yet.
# Slot metadata is only process/case identity, never protocol state.
admission = (results.parent / ".cox-admission.lock").open("a")
fcntl.flock(admission, fcntl.LOCK_EX)
occupied = set(active_cases())
free = []
for slot in range(2):
    handle = (results.parent / f".cox-price-{slot}.lock").open("a+")
    try:
        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        try:
            handle.seek(0)
            occupied.add(json.load(handle)["case"])
        except (ValueError, KeyError):
            occupied.add(f"inherited slot {slot}")
        handle.close()
    else:
        free.append(handle)
price_lock = None
if len(occupied) < 2 and free:
    price_lock = free.pop(0)
    price_lock.seek(0)
    price_lock.truncate()
    json.dump({"case": str(case), "pid": os.getpid()}, price_lock)
    price_lock.flush()
for handle in free:
    handle.close()
admission.close()
if price_lock is None:
    print(json.dumps({"case": case.name, "status": "two Cox commands already active"}))
    raise SystemExit(75)
superseded = results / "superseded.json"
if superseded.exists():
    print(json.dumps({"case": case.name, "status": "superseded benchmark; checkpoint retained",
                      "reason": json.loads(superseded.read_text())["reason"]}))
    raise SystemExit(78)
# Each command still gets one CPU. Spread independent cases over at most
# half the allowed CPUs; leave the first CPU to the concurrent engine job
# when the allocation permits it. The watchdog records the actual affinity.
allowed = sorted(os.sched_getaffinity(0))
pool = allowed[1::2] if len(allowed) >= 4 else allowed[:1]
slot = int.from_bytes(hashlib.sha256(case.name.encode()).digest()[:2], "big") % len(pool)
cpu = pool[slot]
# Independent continuation queues share a small CPU pool. Prefer an unused
# member; if all are occupied, retain one-core execution on the preferred CPU.
cpu_lock = None
def cpu_ticks():
    values = {}
    for line in Path("/proc/stat").read_text().splitlines():
        parts = line.split()
        if parts and parts[0] in {f"cpu{x}" for x in pool}:
            ticks = list(map(int, parts[1:9]))
            values[int(parts[0][3:])] = (sum(ticks), sum(ticks)-ticks[3]-ticks[4])
    return values

before = cpu_ticks()
time.sleep(.1)
after = cpu_ticks()
candidates = pool[slot:] + pool[:slot]
candidates.sort(key=lambda c: (after[c][1]-before[c][1])/max(1, after[c][0]-before[c][0]))
for candidate in candidates:
    handle = (results.parent / f".cox-cpu-{candidate}.lock").open("a")
    try:
        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        handle.close()
        continue
    cpu, cpu_lock = candidate, handle
    break
os.sched_setaffinity(0, {cpu})
if (case / "comparison.json").exists():
    result = checked_result(case / "comparison.json")
    archive_inputs(case)
    print(json.dumps({"case": case.name, "status": result["status"], "errors": result.get("errors")}))
    raise SystemExit(0)
run = len(list(results.glob(f"run-{case.name}-*")))
watchdog = Path(__file__).with_name("p5-cox-watch.py").resolve()
run_directory = results / f"run-{case.name}-{run:04d}"
harness = os.environ.get("DSVERT_COX_HARNESS", "tests/p5/cox-scale.R")
stage = harness
state_path, native_output = case / "state.json", case / "native.json"
if harness in {"tests/p5/cox-scale.R", "tests/p5/cox-gaps.R", "tests/p5/cox-price.R"} and state_path.exists():
    state = json.loads(state_path.read_text())
    actual = json.loads(native_output.read_text()) if native_output.exists() else {}
    if state["Final"] and not actual.get("completed"):
        # This additional harness runs the original identity preflight verbatim.
        # It never marks a guarded fit complete; the ordinary harness must still
        # run the final guard and independent comparison in a later command.
        stage = "tests/p5/cox-native-stage.R"
command = [sys.executable, str(watchdog), str(run_directory), "--",
           "Rscript", stage, str(native), str(guard), str(case), owners, n, p, variant]
def public_progress():
    if not state_path.exists():
        return None
    current = json.loads(state_path.read_text())
    return {key: current[key] for key in ("Pass", "Final", "FinalRow", "Refinement")}

budget = {"stage": stage,
          "score_pass_budget": os.environ.get("DSVERT_COX_PASSES"),
          "final_row_budget": os.environ.get("DSVERT_COX_FINAL_ROWS"),
          "starting_state": public_progress(),
          "runner_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
completed = subprocess.run(command, cwd=server, env=os.environ.copy(), timeout=899, stdout=subprocess.DEVNULL)
if (run_directory / "resources.json").exists():
    budget["ending_state"] = public_progress()
    budget["native_completed"] = False
    if native_output.exists():
        try:
            budget["native_completed"] = json.loads(native_output.read_text()).get("completed", False)
        except (OSError, ValueError):
            # A censored write must not prevent retaining its resource record.
            budget["native_output_readable"] = False
    (run_directory / "cox-budget.json").write_text(json.dumps(budget, indent=2) + "\n")
    resource_record = json.loads((run_directory / "resources.json").read_text())
    print(json.dumps({"case": case.name, **{k: resource_record[k] for k in
                     ("status", "wall_seconds", "core_seconds", "peak_rss_bytes")}}), flush=True)
for name in ("native.log", "native.err"):
    if (case / name).exists():
        shutil.copyfile(case / name, run_directory / name)
if completed.returncode:
    archive_inputs(case)
    raise SystemExit(completed.returncode)
if (case / "comparison.json").exists():
    checked_result(case / "comparison.json")
archive_inputs(case)
print(json.dumps({"case": case.name, "comparison_present": (case / "comparison.json").exists()}))
