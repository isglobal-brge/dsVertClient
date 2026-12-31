"""Run the named ordinary/isolation fixtures as two concurrent analysts.

Usage: python3 tests/p5-p-concurrent.py SERVER BINARY REQUEST_DIRECTORY OUTPUT
Run under p5-run.py. Both children inherit its single CPU and memory watchdog.
"""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

server, binary, requests, output = (Path(x).resolve() for x in sys.argv[1:])
start = time.monotonic()
groups = []
with tempfile.TemporaryDirectory(prefix="guard-concurrent-", dir=output.parent) as temporary:
    for owners in (2, 3):
        children, expected, outputs = [], [], []
        phase = time.monotonic()
        try:
            for index, name in enumerate(("ordinary", "isolating")):
                request = requests / f"fixture-{owners}-{name}.json"
                q, = json.loads(request.read_text())
                target = Path(temporary) / f"{owners}-{index}.json"
                timeout = max(1, int(820-(time.monotonic()-start)))
                env = dict(os.environ, DSVERT_GUARD_INPUT=str(request),
                           DSVERT_GUARD_OUTPUT=str(target), GOMEMLIMIT="512MiB")
                children.append(subprocess.Popen([str(binary), "-test.run=^TestGuardProtectedFile$",
                                "-test.v", f"-test.timeout={timeout}s"], cwd=server, env=env))
                expected.append(q)
                outputs.append(target)
            overlap = sum(child.poll() is None for child in children)
            if overlap != 2:
                raise ValueError("two native guards did not overlap")
            for child in children:
                if child.wait(timeout=max(1, 825-(time.monotonic()-start))):
                    raise ValueError("concurrent native guard failed")
            decisions = []
            for q, target in zip(expected, outputs):
                result, = json.loads(target.read_text())
                if result["name"] != q["Name"] or result["owners"] != owners:
                    raise ValueError("concurrent fixture identity differs")
                if result["pass"] != q["NumericalPass"] or result["production_release"]:
                    raise ValueError("concurrent decision differs")
                if not result["protected_arithmetic"] or not result["domain_assertions"]:
                    raise ValueError("concurrent protected arithmetic missing")
                decisions.append(dict(name=q["Name"], passed=result["pass"], numerical_agreement=True))
            groups.append(dict(owners=owners, overlapping_processes=overlap,
                               elapsed_seconds=time.monotonic()-phase, decisions=decisions))
            print(f"CONCURRENT_GUARD owners={owners} matched=2 overlapping=2", flush=True)
        finally:
            for child in children:
                if child.poll() is None:
                    child.kill()
                    child.wait()
output.write_text(json.dumps(dict(binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
                                 production_release=False, groups=groups), indent=2)+"\n")
