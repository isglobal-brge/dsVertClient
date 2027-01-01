"""Small lifecycle checks for the Cox runner; no native computation."""
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time

here = Path(__file__).resolve().parent
with tempfile.TemporaryDirectory(prefix='cox-supervision-') as name:
    root = Path(name)
    observed = root / 'child.pid'
    child = 'import time; time.sleep(30)'
    parent = ('import subprocess,sys,time; from pathlib import Path; '
              f'p=subprocess.Popen([sys.executable,"-c",{child!r}],start_new_session=True); '
              f'Path({str(observed)!r}).write_text(str(p.pid)); time.sleep(30)')
    watcher = subprocess.Popen([sys.executable, str(here/'p5-cox-watch.py'),
                               str(root/'run'), '--', sys.executable, '-c', parent],
                              stdout=subprocess.DEVNULL)
    deadline = time.monotonic()+10
    while not observed.exists() and time.monotonic()<deadline:
        time.sleep(.05)
    assert observed.exists(), 'watchdog did not launch child'
    pid = int(observed.read_text())
    watcher.send_signal(signal.SIGTERM)
    assert watcher.wait(timeout=10) != 0
    path = Path(f'/proc/{pid}/stat')
    assert not path.exists() or path.read_text().rsplit(')',1)[1].split()[0]=='Z'
    assert json.loads((root/'run/resources.json').read_text())['status']=='failed'
    # A launcher lock is insufficient when an inherited R process survives.
    results = root/'results'; results.mkdir()
    case = results/'breslow-2-1000-20'
    stub = subprocess.Popen(['R', '-c', 'import time; time.sleep(30)', str(case)],
                            executable=sys.executable)
    try:
        completed = subprocess.run([sys.executable, str(here/'p5-cox-run.py'),
                                    str(root), str(root/'native'), str(root/'guard'),
                                    str(results), '2', '1000', '20', 'breslow'],
                                   capture_output=True, text=True, timeout=10)
        assert completed.returncode==75, completed.stdout+completed.stderr
        assert 'inherited harness still running' in completed.stdout
    finally:
        stub.terminate(); stub.wait(timeout=5)
print('PASS Cox descendant cleanup and inherited-process duplicate refusal')
