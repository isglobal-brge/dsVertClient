"""Run one bounded batch of the unchanged 12,600-design suite through H3-H6.

Usage: python3 tests/p5-o-batch.py SERVER BINARY SCRATCH N FIRST COUNT
Invoke this script with tests/p5-run.py. Keep COUNT small enough for its 885s
watchdog; an interrupted batch has no completed result. This driver does not
label a partial collection as the complete suite and never folds three owners.
"""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

server, binary, root = (Path(x).resolve() for x in sys.argv[1:4])
n, count = int(sys.argv[4]), int(sys.argv[6])
first = sys.argv[5]
root.mkdir(parents=True, exist_ok=True)
input_path, output_path = root / "input.json", root / "output.json"
start = time.monotonic()
subprocess.run(["Rscript", "tests/p5/protected-guard-suite.R", str(input_path),
                str(n), str(first), str(count)], cwd=server, check=True, timeout=120)
inputs = json.loads(input_path.read_text())
env = dict(os.environ, DSVERT_GUARD_INPUT=str(input_path),
           DSVERT_GUARD_OUTPUT=str(output_path), GOMEMLIMIT="1450MiB")
subprocess.run([str(binary), "-test.run=^TestGuardProtectedFile$", "-test.v",
                "-test.timeout=850s"], cwd=server, env=env, check=True,
               timeout=max(1, 865 - (time.monotonic() - start)))
outputs = json.loads(output_path.read_text())
if len(inputs) != count or len(outputs) != count:
    raise ValueError("incomplete protected batch")
rows = []
for request, result in zip(inputs, outputs):
    if request["Name"] != result["name"] or result["owners"] != 2 or result["production_release"]:
        raise ValueError("protected fixture identity/scope")
    if any(request["LocalPass"]) and not result["protected_arithmetic"]:
        raise ValueError("missing encrypted arithmetic")
    for i, rho in enumerate(request["Rhos"]):
        if result["pass"][i] and not request["ExactPass"][i]:
            raise ValueError("unexpected pass against pooled QR")
        rows.append(dict(name=request["Name"], rho=int(rho),
                         local=request["LocalPass"][i], exact=request["ExactPass"][i],
                         passed=result["pass"][i]))
record = dict(n=n, first=first, count=count, designs=rows,
              protected_results=outputs, input_sha256=hashlib.sha256(input_path.read_bytes()).hexdigest(),
              binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest())
(root / "batch.json").write_text(json.dumps(record, indent=2) + "\n")
# Keep hashes and completed results, not thousands of clear synthetic columns.
input_path.unlink()
print(f"Completed {count} protected designs at n={n}, starting at {first}.", flush=True)
