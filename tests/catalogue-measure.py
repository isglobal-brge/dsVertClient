"""One-core catalogue comparisons with a 2 GiB process-tree memory limit."""
import argparse
import json
import os
from pathlib import Path
import signal
import subprocess
import time

parser = argparse.ArgumentParser()
parser.add_argument("family")
parser.add_argument("--root", type=Path, required=True)
parser.add_argument("--cpu", type=int, required=True)
parser.add_argument("--rows", type=int, nargs="+", choices=(1000, 10000), default=[1000, 10000])
parser.add_argument("--predictors", type=int, nargs="+", choices=(5, 20), default=[5, 20])
parser.add_argument("--variant", choices=("correlated", "admission"), default="correlated")
args = parser.parse_args()
root = args.root.resolve()
root.mkdir(parents=True, exist_ok=True)
env = os.environ.copy()
for name in ("GOMAXPROCS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    env[name] = "1"
for n in args.rows:
    for p in args.predictors:
        case = root / f"{args.family}-{n}-{p}-{args.variant}"
        case.mkdir(exist_ok=False)
        command = ["taskset", "-c", str(args.cpu), "Rscript", "tests/catalogue-a.R",
                   args.family, str(n), str(p), str(case), args.variant]
        peak = 0
        stopped = False
        start = time.monotonic()
        with (case / "run.log").open("w") as log:
            process = subprocess.Popen(command, env=env, stdout=log, stderr=subprocess.STDOUT,
                                       start_new_session=True)
            while process.poll() is None:
                snapshots = {}
                for path in Path("/proc").glob("[0-9]*/status"):
                    try:
                        fields = dict(line.split(":", 1) for line in path.read_text().splitlines() if ":" in line)
                        snapshots[int(path.parent.name)] = (int(fields["PPid"]),
                            int(fields.get("VmRSS", "0 kB").split()[0]) * 1024)
                    except (OSError, KeyError, ValueError):
                        continue
                children = {process.pid}
                while True:
                    before = len(children)
                    children.update(pid for pid, (parent, _) in snapshots.items() if parent in children)
                    if len(children) == before:
                        break
                peak = max(peak, sum(snapshots.get(pid, (0, 0))[1] for pid in children))
                if peak > 2 * 1024**3:
                    stopped = True
                    os.killpg(process.pid, signal.SIGKILL)
                time.sleep(.25)
        result = dict(family=args.family, n=n, p=p, variant=args.variant, cpu=args.cpu,
                      peak_rss_bytes=peak, process_seconds=time.monotonic()-start,
                      memory_limit_stop=stopped, exit_code=process.returncode)
        (case / "resources.json").write_text(json.dumps(result, indent=2))
        print(json.dumps(result), flush=True)
        if process.returncode:
            raise SystemExit(process.returncode)
