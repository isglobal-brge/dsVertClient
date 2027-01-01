"""Cox watchdog adapter: retain p5-run accounting, clean up on parent loss.

This wrapper changes no shared runner. Each command remains bounded by its
existing 885-second watchdog, including descendants in separate R groups.
"""
import ctypes
import os
from pathlib import Path
import runpy
import signal


def stop_descendants(signum, frame):
    parents = {}
    for path in Path('/proc').glob('[0-9]*/stat'):
        try:
            fields = path.read_text().rsplit(')', 1)[1].split()
            parents[int(path.parent.name)] = int(fields[1])
        except (OSError, ValueError, IndexError):
            continue
    children = {os.getpid()}
    while True:
        expanded = children | {pid for pid, parent in parents.items() if parent in children}
        if expanded == children:
            break
        children = expanded
    for pid in children - {os.getpid()}:
        try:
            os.kill(pid, signal.SIGKILL)
        except ProcessLookupError:
            pass


signal.signal(signal.SIGTERM, stop_descendants)
signal.signal(signal.SIGINT, stop_descendants)
parent = os.getppid()
libc = ctypes.CDLL(None, use_errno=True)
if libc.prctl(1, signal.SIGTERM, 0, 0, 0) != 0:
    raise OSError(ctypes.get_errno(), 'cannot supervise Cox parent lifetime')
if os.getppid() != parent:
    raise SystemExit('Cox parent exited before supervision')
runpy.run_path(str(Path(__file__).with_name('p5-run.py')), run_name='__main__')
