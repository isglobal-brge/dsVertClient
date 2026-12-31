"""Import completed step-I native prices and bounded resident Cox segments."""
import hashlib
import json
from pathlib import Path
import runpy
import sys

helpers = runpy.run_path(str(Path(__file__).with_name('p5-h-prices.py')))
digest = helpers['digest']


def checked_result(result):
    if not result.get('whole_fit_certificate', True) or not all(result.get('certificate', {}).get(k) for k in ('Pass', 'Complete')):
        raise ValueError('fit certificate is incomplete')
    errors = result.get('reference_errors')
    if not errors:
        raise ValueError('fit lacks its R comparison')
    for key, value in errors.items():
        tolerance = 1e-8 * max(1, abs(result['loglik'])) if key == 'loglik' else 1e-8
        if not 0 <= value < tolerance:
            raise ValueError('R reference discrepancy exceeds tolerance')


def resident_record(root):
    job = json.loads((root/'job.json').read_text())
    segments = [json.loads(p.read_text()) for p in sorted(root.glob('segment-*.json'))]
    if not segments:
        raise ValueError('resident benchmark has no accounted segment')
    record = dict(id=root.name, status=segments[-1]['status'], segments=segments,
                  scope='diagnostic-only', price=None, full_protected_fit=False,
                  production_release=False, workers=1, nice=job['nice'], affinity=job['affinity'],
                  binary_sha256=job['binary_sha256'], script_sha256=job['script_sha256'],
                  watchdog_sha256=job['controller_sha256'],
                  wall_seconds=sum(s['wall_seconds'] for s in segments),
                  core_seconds=sum(s['core_seconds'] for s in segments),
                  peak_rss_bytes=max(s['peak_rss_bytes'] for s in segments),
                  accounting='sum active segments; maximum RSS; final traffic counters counted once; idle residence excluded',
                  secret_state_saved=False)
    if any(s['wall_seconds'] >= 900 or s['workers'] != 1 or s['private_state_serialized'] for s in segments):
        raise ValueError('invalid continuation segment')
    if any(s['status'] != 'paused' for s in segments[:-1]):
        raise ValueError('invalid segment sequence')
    cancel = root/'cancel-note.json'
    if cancel.exists():
        record.update(status='cancelled-superseded', note=json.loads(cancel.read_text())['reason'])
        return record
    if record['status'] != 'completed':
        return record
    final = json.loads((root/'exit.json').read_text())
    if final['exit_code'] != 0:
        raise ValueError('resident benchmark did not complete')
    path = root/'fixture'/'cox-results.json'
    results = json.loads(path.read_text())
    if len(results) != 1:
        raise ValueError('expected one completed Cox fit')
    result = next(iter(results.values()))
    checked_result(result)
    inputs = list((root/'fixture').glob('*input.json'))
    if len(inputs) != 1:
        raise ValueError('resident benchmark input is ambiguous')
    profile = json.loads(inputs[0].read_text())
    record.update(scope='native-numerical-fit', result=result, owners=result['owners'], family='cox',
                  rows=len(profile['X']), input_sha256=digest(inputs[0]), events=result['events'],
                  result_sha256=digest(path), residence_seconds=final['residence_seconds'],
                  price=dict(native_serialized_bytes=result['chain']['serialized_payload_bytes']+result['engine_peer_bytes'],
                             scheduled_rounds=result['chain']['scheduled_rounds']+result['engine_rounds'],
                             preprocessing=result['preprocessing'],
                             excludes=['production admission/entry', 'DSI/federation encoding', 'integrated protected influence guard']))
    if result['preprocessing'].get('backend') == 'dealer':
        record['price']['excludes'].append('real engine preprocessing')
    return record


def read_record(path):
    record = helpers['read_record'](path)
    if record['scope'] == 'native-numerical-fit':
        checked_result(record['result'])
    if 'crossed' in record['id']:
        record['family'] = 'gaussian-crossed-reml'
    elif 'pql-general' in record['id'] or 'pql-refined' in record['id']:
        record['family'] = 'binomial-pql-unequal'
    if 'slope' in record['id']:
        record['random_slope'] = True
    return record


def main(args):
    root, cost_path, server_path, gate_path = map(Path, args)
    records = [read_record(p) for p in sorted(root.glob('native-i-*/resources.json'))]
    records += [resident_record(p.parent) for p in sorted(root.glob('native-i-*/job.json'))]
    costs = json.loads(cost_path.read_text())
    costs['step_i_records'] = records
    lines = []
    for key, value in costs.items():
        encoded = ('[\n'+',\n'.join('    '+json.dumps(v, separators=(',', ':')) for v in value)+'\n  ]') if isinstance(value, list) and value else json.dumps(value, separators=(',', ':'))
        lines.append('  '+json.dumps(key)+': '+encoded)
    cost_path.write_text('{\n'+',\n'.join(lines)+'\n}\n')
    server_path.write_text(json.dumps(dict(scope='step-I native numerical observations; no production accepted case', records=records), indent=2)+'\n')
    heading = '## Step I pure-Go batching and remaining-family evidence'
    gate = gate_path.read_text().split(heading)[0].rstrip()
    lines = [heading, '', 'All n=100,000 gate decisions remain undecided. No scale extrapolation is used.',
             'Resident continuation prices require the final R comparison and complete certificate; partial segments have no fit price.',
             'Active segment wall/CPU are summed, peak RSS is the maximum, and cumulative native bytes/rounds are charged once.',
             'Entry remains a test dealer where stated; piece A remains deferred. No endpoint is registered.', '',
             'Family evidence is limited to paired signed-covariate unequal-group PQL, balanced complete Gaussian crossings,',
             'intercept-only private-cohort multinomial, and signed binomial random slopes. It does not complete their general designs.',
             'The first, second and fourth use independently refined R references; raw package discrepancies are retained.', '',
             'The n=1,000 Cox fixture uses 72 fractional bits selected from its public moment-row bound.',
             'The failed 64-bit fit remains unpriced. Dealer prices exclude real preprocessing; every price retains its other exclusions in the ledger.', '',
             'The first 72-bit MASCOT trial stopped at its final-log edaBit memory reservation and remains unpriced.',
             'The compiler now sizes that reservation from the public circuit; the process-tree limit remains 2 GB.', '',
             '| Trial | Status | Scope | Backend | Native GB | Active wall s | CPU s | Peak MB |',
             '| --- | --- | --- | --- | ---: | ---: | ---: | ---: |']
    for record in records:
        price = record['price'] or {}
        size = price.get('native_serialized_bytes', price.get('raw_peer_bytes'))
        size = 'unknown' if size is None else f'{size/1e9:.3f}'
        backend = price.get('preprocessing', record.get('result', {}).get('ot', '—'))
        if isinstance(backend, dict):
            backend = '/'.join(str(backend[k]) for k in ('backend', 'bit_backend', 'ot_extension') if backend.get(k))
        lines.append(f"| {record['id']} | {record['status']} | {record['scope']} | {backend} | {size} | {record['wall_seconds']:.2f} | {record['core_seconds']:.2f} | {record['peak_rss_bytes']/1e6:.1f} |")
    gate_path.write_text(gate+'\n\n'+'\n'.join(lines)+'\n')
    print(f"Imported {len(records)} trials; {sum(r['price'] is not None for r in records)} completed native prices.")


if __name__ == '__main__':
    main(sys.argv[1:])
