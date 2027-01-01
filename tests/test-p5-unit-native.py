"""Process lifecycle checks for the test-only live controller."""
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time
import unittest

CONTROLLER = Path(__file__).with_name("p5-unit-native.py")
WORKER = '''#!/usr/bin/env python3
import json,os,pathlib
control=pathlib.Path(os.environ["DSVERT_UNIT_CONTROL"])
output=pathlib.Path(os.environ.get("DSVERT_COX_OUTPUT",os.environ.get("DSVERT_SCALE_FIT_OUTPUT")))
assert not (output.parent/"r-active").exists()
progress={"sequence":1,"phase":"retained-state","status":"continuation","completed":False}
(control.parent/"checkpoint.json").write_text(json.dumps(progress))
with control.open() as stream: command=stream.read().strip()
assert command=="1"
output.write_text(json.dumps({"whole_fit_certificate":True,"completed":True,"pid":os.getpid()}))
'''


class LiveController(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(dir=os.environ.get("DSVERT_UNIT_TEST_TMPDIR"))
        self.root = Path(self.temporary.name)
        self.worker = self.root / "worker"
        self.worker.write_text(WORKER)
        self.worker.chmod(0o700)
        self.source = self.root / "input.json"
        self.source.write_text("{}")
        self.output = self.root / "output.json"
        self.env = {**os.environ, "DSVERT_UNIT_NATIVE": str(self.worker),
                    "DSVERT_SCALE_FIT_INPUT": str(self.source), "DSVERT_SCALE_FIT_OUTPUT": str(self.output)}

    def invoke(self):
        return subprocess.run([sys.executable, str(CONTROLLER)], env=self.env,
                              capture_output=True, text=True, timeout=20)

    def state(self):
        return json.loads((self.root / ".live/session.json").read_text())

    def tearDown(self):
        path = self.root / ".live/session.json"
        if path.exists():
            state = json.loads(path.read_text())
            stat = Path(f"/proc/{state['pid']}/stat")
            if stat.exists() and stat.read_text().rsplit(")", 1)[1].split()[19] == state["start"]:
                try:
                    os.killpg(state["pid"], signal.SIGKILL)
                except ProcessLookupError:
                    pass
                for _ in range(100):
                    if not stat.exists() or stat.read_text().rsplit(")",1)[1].split()[0] == "Z":
                        break
                    time.sleep(.01)
                else:
                    self.fail("test worker still running")
        self.temporary.cleanup()

    def test_same_process_resumes_and_exits(self):
        first = self.invoke()
        self.assertEqual(first.returncode, 0, first.stderr)
        before = self.state()
        self.assertEqual(before["status"], "checkpoint")
        second = self.invoke()
        self.assertEqual(second.returncode, 0, second.stderr)
        after = self.state()
        self.assertEqual(before["pid"], after["pid"])
        self.assertEqual(after["status"], "completed")
        self.assertEqual(json.loads(self.output.read_text())["pid"], before["pid"])
        self.assertEqual(after["process_end"], "waited for native exit")

    def test_changed_input_refuses_without_restarting(self):
        self.assertEqual(self.invoke().returncode, 0)
        before = self.state()
        self.source.write_text('{"changed":true}')
        result = self.invoke()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("identity or state changed", result.stderr)
        self.assertEqual(before["pid"], self.state()["pid"])

    def test_lost_process_refuses_without_replay(self):
        self.assertEqual(self.invoke().returncode, 0)
        before = self.state()
        os.killpg(before["pid"], signal.SIGKILL)
        time.sleep(.1)
        result = self.invoke()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("live session lost", result.stderr)
        self.assertEqual(before["pid"], self.state()["pid"])

    def test_large_cox_runs_native_between_R_phases(self):
        fake_r = self.root / "Rscript"
        fake_r.write_text('''#!/usr/bin/env python3
import json,pathlib,sys
root=pathlib.Path(sys.argv[4])
active=root/"r-active";active.touch()
with (root/"r-invocations").open("a") as log:log.write("R\\n")
(root/"input.json").write_text("{}")
output=root/"native.json"
if output.exists() and json.loads(output.read_text()).get("completed"):
 (root/"comparison.json").write_text("{}")
elif (root/"initial-prepared").exists():
 (root/".native-ready").touch()
else:
 (root/"initial-prepared").touch()
active.unlink()
''')
        fake_r.chmod(0o700)
        env = {**self.env, "PATH": str(self.root) + os.pathsep + os.environ["PATH"]}
        runner = CONTROLLER.with_name("p5-unit-run.py")
        command = [sys.executable, str(runner), str(self.root), str(self.worker),
                   str(self.worker), str(self.root), "cox", "2", "100000", "20"]
        def advance():
            result = subprocess.run(command, env=env, capture_output=True, text=True, timeout=20)
            self.assertEqual(result.returncode, 0, result.stderr)
        advance()  # initial guard phase
        advance()  # prepared native input, R exits
        advance()  # first native checkpoint, no R process
        before = self.state()
        self.assertEqual(before["status"], "checkpoint")
        self.assertFalse(self.source.exists())
        advance()  # lossless input restoration, same native process resumes
        self.assertEqual(self.state()["pid"], before["pid"])
        self.assertEqual(self.state()["status"], "completed")
        advance()  # final R comparison only after native exit
        self.assertEqual((self.root / "r-invocations").read_text().splitlines(), ["R"] * 3)
        self.assertTrue((self.root / "comparison.json").exists())
        self.assertEqual(len(list(self.root.glob("command-*.json"))), 5)
        self.assertEqual([json.loads((self.root / f"command-{i}.json").read_text())["phase"]
                          for i in range(5)], ["R", "R", "native", "native", "R"])


if __name__ == "__main__":
    unittest.main()
