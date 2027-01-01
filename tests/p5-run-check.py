"""Functional lifecycle checks: python3 tests/p5-run-check.py SCRATCH."""
import json
import os
from pathlib import Path
import subprocess
import sys

root = Path(sys.argv[1]).resolve()
root.mkdir(parents=True, exist_ok=False)
runner = Path(__file__).with_name("p5-run.py")
child = "import time; end=time.monotonic()+.2\nwhile time.monotonic()<end: pass\ntime.sleep(30)"
for mode in ("success", "parent-exit", "deadline"):
    pidfile = root / (mode + ".pid")
    if mode == "success":
        code = "print('completed child')"
    else:
        code = ("import os,subprocess,sys,time; from pathlib import Path; "
                f"p=subprocess.Popen([sys.executable,'-c',{child!r}],start_new_session=True); "
                f"Path({str(pidfile)!r}).write_text(str(p.pid)); "
                "time.sleep(" + (".4" if mode == "parent-exit" else "30") + ")")
    env = dict(os.environ, DSVERT_P5_LIMIT_SECONDS="1")
    run = subprocess.run([sys.executable, str(runner), str(root / mode), "--",
                          sys.executable, "-c", code], env=env, capture_output=True, text=True, timeout=10)
    result = json.loads((root / mode / "resources.json").read_text())
    expected = {"success": "completed", "parent-exit": "failed-orphaned-child", "deadline": "censored-time"}[mode]
    assert result["status"] == expected, result
    assert (run.returncode == 0) == (mode == "success"), run.stdout
    if mode != "success":
        assert not Path("/proc", pidfile.read_text()).exists(), "native child survived watchdog"
        assert result["core_seconds"] >= .1, "adopted child CPU was not reaped"
    assert result["wall_seconds"] < 6
print("PASS normal exit, adopted-child cleanup, deadline cleanup and CPU accounting")
