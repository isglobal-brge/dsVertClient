"""One bounded continuation of a synthetic share-layer whole-fit comparison.

Usage: python3 tests/p5-q2-run.py SERVER BINARY ROOT FAMILY OWNERS [N P K CORRELATION]
Run each invocation under p5-run.py. Repeat until completed.json exists.
Only public solver state persists; the native process makes fresh keys/shares.
"""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

server, binary, root = (Path(s).resolve() for s in sys.argv[1:4])
case = sys.argv[4:]
root.mkdir(parents=True, exist_ok=True)
if (root / "superseded.json").exists():
    raise SystemExit("this observation was superseded; use a fresh result folder")
snapshot = root / "sources"
if snapshot.exists():
    server = snapshot
script = server / "tests/p5/test-scale-fit.R"
fingerprint = {"binary": hashlib.sha256(binary.read_bytes()).hexdigest(),
               "harness": hashlib.sha256(script.read_bytes()).hexdigest(), "case": case,
               "helpers": {name: hashlib.sha256((server / "tests/p5" / name).read_bytes()).hexdigest()
                           for name in ("scale-fit-gates.R", "protected-guard.R", "exact-guard-reference.R", "joint-guard-reference.R")},
               "guard_binary": hashlib.sha256(Path(os.environ["DSVERT_SCALE_GUARD_BINARY"]).read_bytes()).hexdigest()
                               if os.environ.get("DSVERT_SCALE_GUARD_BINARY") else None,
               "iteration_cap": os.environ.get("DSVERT_SCALE_FIT_CAP", "100")}
manifest = root / "manifest.json"
if manifest.exists():
    if json.loads(manifest.read_text()) != fingerprint:
        raise SystemExit("continuation executable, harness or case changed")
else:
    manifest.write_text(json.dumps(fingerprint, indent=2) + "\n")
if not snapshot.exists():
    # Keep the exact R source used by this continuation, even if the working
    # checkout advances while a native command is running. No data or keys live
    # in this snapshot. Existing manifests must match before it is created.
    for name in ("tests/p5/test-scale-fit.R", "R/modelLeverage.R", *(
            "tests/p5/"+name for name in fingerprint["helpers"])):
        target = snapshot / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(server / name, target)
    server = snapshot
    script = server / "tests/p5/test-scale-fit.R"
if (root / "completed.json").exists() or (root / "refused.json").exists():
    print("already completed")
    raise SystemExit(0)
attempt = len(list(root.glob("attempt-*.json")))
env = os.environ.copy()
(root / "tmp").mkdir(exist_ok=True, mode=0o700)
env["TMPDIR"] = str(root / "tmp")
n = int(case[2]) if len(case) > 2 else 120
env.setdefault("DSVERT_SCALE_FIT_PASSES", "1" if n >= 1000 else "4")
run = subprocess.run(["Rscript", str(script), str(binary), str(root / "fixture"), *case],
                     env=env, cwd=str(server), capture_output=True, text=True, timeout=878)
(root / f"attempt-{attempt}.log").write_text(run.stdout + run.stderr)
record = {"attempt": attempt, "returncode": run.returncode, "fingerprint": fingerprint}
if run.returncode == 0:
    output = root / "fixture/output.json"
    record["output_sha256"] = hashlib.sha256(output.read_bytes()).hexdigest()
    result = json.loads(output.read_text())
    record["gates"] = result.get("gates", {})
    if result.get("status") == "refused":
        record["status"] = "refused"
        record["refusal"] = result
        (root / "refused.json").write_text(json.dumps(record, indent=2) + "\n")
    elif result.get("status") == "continuation":
        record["status"] = "continuation"
        record["passes"] = result["passes"]
    else:
        comparison = json.loads((root / "fixture/comparison.json").read_text())
        record["status"] = ("completed whole fit with H8 band coverage" if comparison["actual"].get("guard_integrated")
                            else "completed numerical fit; release gates separate")
        record["comparison"] = comparison
        record["input_sha256"] = hashlib.sha256((root / "fixture/input.json").read_bytes()).hexdigest()
        (root / "completed.json").write_text(json.dumps(record, indent=2) + "\n")
else:
    record["status"] = "failed"
(root / f"attempt-{attempt}.json").write_text(json.dumps(record, indent=2) + "\n")
print(json.dumps({k: record[k] for k in ("attempt", "status", "returncode")}))
raise SystemExit(run.returncode)
