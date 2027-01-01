"""Advance one bounded step-B price continuation for one owner roster.

Usage: p5-cox-grid-b.py SERVER OLD_NATIVE NEW_NATIVE GUARD OLD_RESULTS NEW_RESULTS OWNERS [--list]
Old identities remain pinned. New split and cap-four exact prices use the new
binary and fixture. A censored point is retained and never retried silently.
"""
import fcntl
import json
import os
from pathlib import Path
import re
import subprocess
import sys

server, old_native, new_native, guard, old_root, new_root = map(
    lambda x: Path(x).resolve(), sys.argv[1:7])
owners = int(sys.argv[7])
listing = sys.argv[8:] == ['--list']
if owners not in (2, 3) or (sys.argv[8:] and not listing):
    raise SystemExit('expected two or three owners, optionally --list')
pending = []
for n in (1000, 10000, 100000):
    for variant in ('breslow', 'efron', 'strata', 'start-stop', 'status', 'exact', 'split'):
        root = new_root if variant in ('exact', 'split') else old_root
        root.mkdir(parents=True, exist_ok=True)
        name = f'{variant}-{owners}-{n}-20'
        case = root/name
        if (case/'comparison.json').exists():
            continue
        records = [json.loads(p.read_text()) for p in root.glob(f'run-{name}-*/resources.json')]
        if any(record['status'] != 'completed' for record in records):
            continue
        handle = (root/f'.{name}.lock').open('a')
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            handle.close()
            continue
        handle.close()
        pending.append((n, variant, root, name))
if listing:
    print(json.dumps({'pending': [row[3] for row in pending]}, indent=2))
    raise SystemExit(0)
if not pending:
    print(json.dumps({'owners': owners, 'status': 'no runnable points; inspect completed and censored records'}))
    raise SystemExit(0)
n, variant, root, name = pending[0]
new_case = root == new_root
env = os.environ.copy()
env['DSVERT_COX_HARNESS'] = 'tests/p5/cox-price.R' if new_case else 'tests/p5/cox-scale.R'
# Bound per-command work while reusing live setup over several small passes.
# Each checkpoint has only public iterates and aggregate enclosures.
passes = (6 if owners == 2 else 3) if n == 1000 and not new_case else 1
# A completed command gives a conservative per-pass observation that includes
# its fresh setup. Use the slowest of the last three observations and aim at
# seven minutes, leaving room for contention under the unchanged watchdog.
# No extrapolation enters the price evidence; this only schedules actual work.
observations = []
later_passes = []
observed_passes = 0
for path in sorted(root.glob(f'run-{name}-*/resources.json')):
    record = json.loads(path.read_text())
    log = path.parent/'native.log'
    if record['status'] != 'completed' or not log.exists():
        continue
    stamps = [float(match.group(1)) for line in log.read_text().splitlines()
              if 'Cox pass=' in line
              for match in [re.search(r'seconds=([0-9.]+)', line)] if match]
    count = len(stamps)
    if count:
        steps = [stamps[0], *(b-a for a, b in zip(stamps, stamps[1:]))]
        overhead = max(0, record['wall_seconds']-stamps[-1])
        observations.append(max(record['wall_seconds']/count, max(steps)+overhead))
        later_passes.append(max(steps[1:]) if len(steps) > 1 else None)
        observed_passes += count
# A zero-coefficient first pass can be cheaper than subsequent evaluations.
# Observe another command, or an initial multi-pass batch, before scaling up.
if len(observations) >= 2 or observed_passes >= 3:
    passes = max(1, min(32, int(420/max(observations[-3:]))))
    state_path = root/name/'state.json'
    current = json.loads(state_path.read_text()) if state_path.exists() else {}
    tails = [value for value in later_passes[-3:] if value is not None]
    if tails and current.get('Refinement', 0) == 0:
        # Live passes reuse setup. Charge the slowest observed first/individual
        # pass once, then the slowest later pass plus 25% for each additional
        # pass. Refined stages retain the simpler conservative rule above.
        spare = max(0, 420-max(observations[-3:]))
        passes = max(1, min(32, 1+int(spare/(1.25*max(tails)))))
env['DSVERT_COX_PASSES'] = str(passes)
final_rows = (
    1 if new_case else 20 if n == 1000
    else (10 if owners == 2 else 5) if n == 10000 else 1)
# Exact final columns are independent score probes. Start with one measured
# column (including setup and likelihood), then conservatively charge each
# additional column as another measured score pass, including its setup.
# No such rule is applied to analytic rows, whose costs grow with their index.
if new_case and variant == 'exact' and observations:
    single_columns = []
    current_state = json.loads((root/name/'state.json').read_text())
    for path in sorted(root.glob(f'run-{name}-*/cox-budget.json')):
        budget = json.loads(path.read_text())
        start, end = budget.get('starting_state'), budget.get('ending_state')
        resource_path = path.parent/'resources.json'
        if (budget['stage'] != 'tests/p5/cox-native-stage.R'
                or budget.get('final_row_budget') != '1' or not start or not end
                or not start['Final'] or end['Refinement'] != start['Refinement']
                or start['Refinement'] != current_state['Refinement']
                or not resource_path.exists()):
            continue
        record = json.loads(resource_path.read_text())
        if (record['status'] == 'completed' and
                (end['FinalRow'] == start['FinalRow']+1 or budget.get('native_completed'))):
            single_columns.append(record['wall_seconds'])
    if single_columns:
        extra = max(0, 420-max(single_columns))
        final_rows = min(4, 1+int(extra/max(observations[-3:])))
env['DSVERT_COX_FINAL_ROWS'] = str(final_rows)
command = [sys.executable, str(Path(__file__).with_name('p5-cox-run.py')),
           str(server), str(new_native if new_case else old_native), str(guard),
           str(root), str(owners), str(n), '20', variant]
print(json.dumps({'case': name, 'status': 'one bounded continuation',
                  'score_pass_budget': passes,
                  'final_row_budget': int(env['DSVERT_COX_FINAL_ROWS'])}), flush=True)
raise SystemExit(subprocess.run(command, env=env, timeout=899).returncode)
