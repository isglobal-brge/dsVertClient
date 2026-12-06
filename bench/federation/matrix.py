#!/usr/bin/env python3
"""Sequential, externally bounded DSLite matrix; retain censored results."""
import argparse
import csv
import itertools
import json
import os
from pathlib import Path
import signal
import subprocess
import time

parser = argparse.ArgumentParser()
parser.add_argument("--output", type=Path, required=True)
parser.add_argument("--rscript", required=True)
parser.add_argument("--library", required=True)
parser.add_argument("--binary", required=True)
parser.add_argument("--seconds", type=int, default=1200)
parser.add_argument("--families", nargs="+", default=["binomial", "poisson", "gaussian"])
parser.add_argument("--rows", nargs="+", type=int, default=[1000, 10000])
parser.add_argument("--columns", nargs="+", type=int, default=[5, 20])
parser.add_argument("--servers", nargs="+", type=int, default=[2, 3])
args = parser.parse_args()
if not 1 <= args.seconds <= 1440:
    parser.error("--seconds must be between 1 and 1440")
out = args.output.resolve()
out.mkdir(parents=True, exist_ok=True)
env = dict(os.environ, R_LIBS=args.library, DSVERT_MPC_BINARY=args.binary)
rows = []
for family, n, p, servers in itertools.product(args.families, args.rows, args.columns, args.servers):
    directory = out / f"{family}-{n}-{p}-{servers}"
    directory.mkdir(exist_ok=True)
    metrics = directory / "events.csv"
    if metrics.exists():
        raise SystemExit(f"Refusing to overwrite existing evidence: {metrics}")
    env.update(DSVERT_SERVERS=str(servers), DSVERT_BENCH_METRICS=str(metrics))
    started = time.monotonic()
    with (directory / "run.log").open("w") as log:
        process = subprocess.Popen([args.rscript, "bench/federation/run.R", family,
            str(n), str(p), str(directory)], env=env, stdout=log,
            stderr=subprocess.STDOUT, start_new_session=True)
        try:
            code = process.wait(timeout=args.seconds)
        except subprocess.TimeoutExpired:
            # Kill the complete fixture, including local Go workers. R's exit
            # hooks cannot be relied on after an external hard deadline.
            os.killpg(process.pid, signal.SIGKILL)
            process.wait()
            code = 124
    events = []
    if metrics.exists():
        with metrics.open() as stream:
            events = list(csv.DictReader(stream))
    def total(kind, field):
        return sum(float(e[field]) for e in events if e["kind"] == kind and e[field] != "NA")
    row = dict(family=family, n=n, p=p, servers=servers, status=code,
        seconds=round(time.monotonic()-started, 3), cap_seconds=args.seconds,
        ds_cycles=total("datashield", "cycles"),
        ds_site_calls=total("datashield", "sites"),
        ds_request_upper_bytes=total("datashield", "request_bytes"),
        ds_response_r_serialized_bytes=total("datashield", "response_bytes"),
        worker_request_bytes=total("worker", "request_bytes"),
        worker_response_bytes=total("worker", "response_bytes"),
        last_event="/".join(events[-1][k] for k in ("kind", "name", "event")) if events else "none")
    rows.append(row)
    (directory / "status.json").write_text(json.dumps(row, indent=2)+"\n")
    with (out / "matrix.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=row)
        writer.writeheader()
        writer.writerows(rows)
    print(json.dumps(row), flush=True)
