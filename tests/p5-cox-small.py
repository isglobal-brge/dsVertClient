"""Advance one step-B small whole-fit continuation for one owner roster.

Usage: python3 tests/p5-cox-small.py SERVER NATIVE GUARD RESULTS OWNERS
Two independently invoked rosters share p5-cox-run's two-command limit.
"""
import json
import os
from pathlib import Path
import subprocess
import sys

server, native, guard, root = map(lambda value: Path(value).resolve(), sys.argv[1:5])
owners = int(sys.argv[5])
if owners not in (2, 3):
    raise SystemExit('expected two or three owners')
for variant in ('split', 'strata-owner', 'efron-status', 'exact-status'):
    case = root/f'{variant}-{owners}-120-3'
    if (case/'comparison.json').exists():
        comparison = json.loads((case/'comparison.json').read_text())
        actual = comparison.get('actual', {})
        if not (actual.get('completed') and actual.get('guard_integrated')
                and actual.get('certificate', {}).get('Pass')):
            raise SystemExit(f'{case.name}: whole-fit comparison is not complete')
        continue
    records = [json.loads(p.read_text()) for p in root.glob(f'run-{case.name}-*/resources.json')]
    if any(record['status'] != 'completed' for record in records):
        print(json.dumps({'case': case.name, 'status': 'inspect failed/censored command before resuming'}))
        raise SystemExit(1)
    env = os.environ.copy()
    env['DSVERT_COX_HARNESS'] = 'tests/p5/cox-gaps.R'
    env['DSVERT_COX_PASSES'] = '12' if owners == 2 else '4'
    env['DSVERT_COX_FINAL_ROWS'] = '1' if owners == 3 and variant == 'exact-status' else '3'
    command = [sys.executable, str(Path(__file__).with_name('p5-cox-run.py')),
               str(server), str(native), str(guard), str(root), str(owners), '120', '3', variant]
    raise SystemExit(subprocess.run(command, env=env, timeout=899).returncode)
print(json.dumps({'owners': owners, 'status': 'four small whole-fit comparisons present'}))
