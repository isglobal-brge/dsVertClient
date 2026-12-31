"""One bounded continuation of a synthetic share-layer whole-fit comparison.

Usage: python3 tests/p5-q2-run.py SERVER BINARY ROOT FAMILY OWNERS [N P K CORRELATION]
Run each invocation under p5-run.py. Repeat until completed.json exists.
Only public solver state persists; the native process makes fresh keys/shares.
"""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

server, binary, root = (Path(s).resolve() for s in sys.argv[1:4])
case = sys.argv[4:]
root.mkdir(parents=True, exist_ok=True)
script = server / "tests/p5/test-scale-fit.R"
fingerprint = {"binary": hashlib.sha256(binary.read_bytes()).hexdigest(),
               "harness": hashlib.sha256(script.read_bytes()).hexdigest(), "case": case}
manifest = root / "manifest.json"
if manifest.exists():
    if json.loads(manifest.read_text()) != fingerprint:
        raise SystemExit("continuation executable, harness or case changed")
else:
    manifest.write_text(json.dumps(fingerprint, indent=2) + "\n")
if (root / "completed.json").exists():
    print("already completed")
    raise SystemExit(0)
attempt = len(list(root.glob("attempt-*.json")))
env = os.environ.copy()
env.setdefault("DSVERT_SCALE_FIT_PASSES", "4")
run = subprocess.run(["Rscript", str(script), str(binary), str(root / "fixture"), *case],
                     env=env, capture_output=True, text=True, timeout=878)
(root / f"attempt-{attempt}.log").write_text(run.stdout + run.stderr)
record = {"attempt": attempt, "returncode": run.returncode, "fingerprint": fingerprint}
if run.returncode == 0:
    output = root / "fixture/output.json"
    record["output_sha256"] = hashlib.sha256(output.read_bytes()).hexdigest()
    result = json.loads(output.read_text())
    if result.get("status") == "continuation":
        record["status"] = "continuation"
        record["passes"] = result["passes"]
    else:
        comparison = json.loads((root / "fixture/comparison.json").read_text())
        record["status"] = "completed numerical fit; release gates separate"
        record["comparison"] = comparison
        record["input_sha256"] = hashlib.sha256((root / "fixture/input.json").read_bytes()).hexdigest()
        (root / "completed.json").write_text(json.dumps(record, indent=2) + "\n")
else:
    record["status"] = "failed"
(root / f"attempt-{attempt}.json").write_text(json.dumps(record, indent=2) + "\n")
print(json.dumps({k: record[k] for k in ("attempt", "status", "returncode")}))
raise SystemExit(run.returncode)
