"""Named functional admission and H8 fixtures; never a model-price substitute.

Usage: python3 tests/p5-q2-refusals.py SERVER GUARD_BINARY SCRATCH OWNERS
"""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

server, binary, root = (Path(s).resolve() for s in sys.argv[1:4])
owners = int(sys.argv[4])
root.mkdir(parents=True, exist_ok=False)
results = []
for name, classes, n, p, keep_class, want in (
        ("ordinary", 3, 120, 2, 0, True),
        ("rare-class-after-private-eligibility", 3, 120, 2, 4, False),
        ("binary-rare", 2, 120, 2, 4, False),
        ("five-class-rare", 5, 120, 2, 4, False),
        ("cohort-below-minimum", 3, 119, 20, 0, False),
        ("cohort-at-minimum", 3, 120, 20, 0, True),
        ("class-at-minimum", 3, 120, 2, 5, True),
        ("binary-class-at-minimum", 2, 120, 2, 5, True),
        ("five-class-at-minimum", 5, 120, 2, 5, True)):
    folder = root / name
    folder.mkdir()
    y = [i % classes for i in range(n)]
    eligibility = [[1]*n for _ in range(owners)]
    if keep_class:
        indices = [i for i in range(n) if y[i] == classes-1]
        for i in indices[keep_class:]:
            eligibility[-1][i] = 0
    data = dict(Y=y, ColumnOwners=[j % owners for j in range(p)], Owners=owners,
                Classes=classes, Family="multinomial", Eligibility=eligibility)
    path, output = folder / "input.json", folder / "output.json"
    path.write_text(json.dumps(data))
    env = dict(os.environ, DSVERT_SCALE_ADMISSION_INPUT=str(path), DSVERT_SCALE_ADMISSION_OUTPUT=str(output))
    run = subprocess.run([str(binary), "-test.run=^TestScaleAdmissionFile$", "-test.v", "-test.timeout=870s"],
                         env=env, capture_output=True, text=True, timeout=875)
    (folder / "native.log").write_text(run.stdout+run.stderr)
    if run.returncode:
        raise SystemExit(f"admission fixture failed: {name}")
    result = json.loads(output.read_text())
    if result["admitted"] != want or result["counts_opened"] != 0 or result["output_bits"] != 1:
        raise SystemExit(f"admission fixture disagreed: {name}")
    results.append(dict(name=name, expected=want, result=result,
                        input_sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
if "--admission-only" in sys.argv[5:]:
    (root / "completed.json").write_text(json.dumps(dict(owners=owners, admission=results,
        scope="named protected admission boundary fixtures",
        binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest()), indent=2)+"\n")
    print("PASS", len(results), "admission cases", owners, "owners")
    raise SystemExit(0)
path, output = root / "guard-input.json", root / "guard-output.json"
subprocess.run(["Rscript", "tests/p5/protected-guard-fixtures.R", str(path), str(owners)],
               cwd=server, check=True, timeout=120)
env = dict(os.environ, DSVERT_GUARD_INPUT=str(path), DSVERT_GUARD_OUTPUT=str(output), GOMEMLIMIT="1250MiB")
run = subprocess.run([str(binary), "-test.run=^TestGuardProtectedFile$", "-test.v", "-test.timeout=870s"],
                     env=env, capture_output=True, text=True, timeout=875)
(root / "guard.log").write_text(run.stdout+run.stderr)
if run.returncode:
    raise SystemExit("named H8 fixture command failed")
guards = json.loads(output.read_text())
for value in guards:
    should_pass = value["name"] in ("ordinary", "no_intercept", "k_five", "duplicate_0.05")
    if len(value["pass"]) != 2 or any(bit != should_pass for bit in value["pass"]):
        raise SystemExit("named H8 decision differs from the declared fixture")
(root / "completed.json").write_text(json.dumps(dict(owners=owners, admission=results, guard=guards,
    scope="named functional admission and H8 refusal fixtures",
    binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest()), indent=2)+"\n")
print("PASS", len(results), "admission cases and", len(guards), "H8 designs", owners, "owners")
