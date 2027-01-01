"""Run bounded, resumable share-layer TOTALS comparisons (not fitted models).

Usage: python3 tests/p5-q-run.py SERVER BINARY SCRATCH FIRST COUNT
Wrap each invocation in tests/p5-run.py. Completed numerical comparisons are
checkpointed; no keys, shares, masks or cryptographic session state persist.
"""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

server, binary, root = map(lambda x: Path(x).resolve(), sys.argv[1:4])
first, count = map(int, sys.argv[4:6])
root.mkdir(parents=True, exist_ok=True)
script = server / "tests/p5/test-scale-totals.R"
source = script.read_bytes()
fingerprint = {"binary": hashlib.sha256(binary.read_bytes()).hexdigest(),
               "harness": hashlib.sha256(source).hexdigest()}
snapshot = root / "harness.R"
if snapshot.exists() and snapshot.read_bytes() != source:
    raise SystemExit("continuation harness fingerprint differs")
snapshot.write_bytes(source)
script = snapshot
cases = [(family, owners, 120, 3, 4, correlation)
         for owners in (2, 3)
         for family, correlation in (("gaussian", "independence"),
             ("gaussian", "exchangeable"), ("poisson", "exchangeable"),
             ("binomial", "exchangeable"), ("gaussian", "ar1"),
             ("gaussian", "unstructured"))]
cases += [("multinomial", owners, 120, 3, k, "independence")
          for owners in (2, 3) for k in (2, 4, 5)]
if first < 0 or count < 1 or first + count > len(cases):
    raise SystemExit("invalid public case range")
for index in range(first, first + count):
    case = cases[index]
    folder = root / str(index)
    done = folder / "completed.json"
    if done.exists():
        if json.loads(done.read_text())["fingerprint"] != fingerprint:
            raise SystemExit("completed source/binary fingerprint differs")
        continue
    if folder.exists():
        raise SystemExit("retain incomplete attempt; choose a fresh scratch directory")
    folder.mkdir()
    result = subprocess.run(["Rscript", str(script), str(binary), str(folder),
                             *map(str, case)], capture_output=True, text=True, timeout=878)
    (folder / "driver.log").write_text(result.stdout + result.stderr)
    if result.returncode:
        raise SystemExit(f"totals comparison {index} failed; see retained driver log")
    comparison = json.loads((folder / "comparison.json").read_text())
    evidence = {"index": index, "case": case, "fingerprint": fingerprint,
                "input_sha256": hashlib.sha256((folder / "input.json").read_bytes()).hexdigest(),
                "comparison": comparison}
    done.write_text(json.dumps(evidence, indent=2) + "\n")
    print(json.dumps({"completed": index, "case": case,
                      "scope": comparison["scope"]}), flush=True)
