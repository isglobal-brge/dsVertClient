"""Two independent whole-fit processes on the watchdog's single CPU.

Usage: python3 tests/p5-q2-concurrent.py BINARY SCRATCH OWNERS
Only synthetic inputs and public results are saved. No share session persists.
"""
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

binary, root = (Path(s).resolve() for s in sys.argv[1:3])
owners = int(sys.argv[3])
root.mkdir(parents=True, exist_ok=False)
children = []
for which in (0, 1):
    folder = root / str(which)
    folder.mkdir()
    y = [i % 2 for i in range(12)]
    if which:
        y[0] = 1
    request = dict(X=[[1] for _ in y], Y=y, ColumnOwners=[0], Owners=owners,
                   Classes=2, Family="multinomial", Box=1)
    path, output = folder / "input.json", folder / "output.json"
    path.write_text(json.dumps(request))
    env = os.environ.copy()
    for key in ("DSVERT_SCALE_FIT_STATE", "DSVERT_SCALE_FIT_PASSES", "DSVERT_SCALE_FIT_CAP"):
        env.pop(key, None)
    env.update(DSVERT_SCALE_FIT_INPUT=str(path), DSVERT_SCALE_FIT_OUTPUT=str(output), GOMEMLIMIT="650MiB")
    log = (folder / "native.log").open("w")
    process = subprocess.Popen([str(binary), "-test.run=^TestScaleFitFile$", "-test.v", "-test.timeout=870s"],
                               env=env, stdout=log, stderr=subprocess.STDOUT)
    children.append((which, process, log, output))
results = []
for which, process, log, output in children:
    code = process.wait(timeout=875)
    log.close()
    if code:
        raise SystemExit("concurrent numerical fit failed")
    value = json.loads(output.read_text())
    successes = 6 + which
    beta = math.log(successes / (12-successes))
    se = math.sqrt(12 / (successes*(12-successes)))
    if (not value["whole_fit_certificate"] or not value["certificate"]["Pass"]
            or abs(value["coefficients"][0]-beta) >= 1e-8 or abs(value["se"][0]-se) >= 1e-8):
        raise SystemExit("concurrent analytic comparison failed")
    results.append(value)
(root / "completed.json").write_text(json.dumps(dict(owners=owners, results=results,
    scope="two concurrent numerical fits; guard components are checked separately",
    binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest()), indent=2)+"\n")
print("PASS two independent whole fits", owners, "owners")
