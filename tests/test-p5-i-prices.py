import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

spec = importlib.util.spec_from_file_location('prices', Path(__file__).with_name('p5-i-prices.py'))
prices = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prices)


class SegmentAccounting(unittest.TestCase):
    def fixture(self, root, status='completed'):
        def write(name, value):
            (root/name).write_text(json.dumps(value))
        write('job.json', dict(nice=10, affinity=[0], binary_sha256='binary', script_sha256='script', controller_sha256='controller'))
        for i, state in enumerate(['paused', status]):
            write(f'segment-{i+1:03d}.json', dict(status=state, workers=1, private_state_serialized=False,
                 wall_seconds=10+i, core_seconds=8+i, peak_rss_bytes=100+i))
        if status != 'completed':
            return
        write('exit.json', dict(exit_code=0, residence_seconds=99))
        (root/'fixture').mkdir()
        write('fixture/input.json', dict(X=[[0, 0]]*1000))
        write('fixture/cox-results.json', {'fit': dict(owners=2, events=100, certificate=dict(Pass=True, Complete=True),
              reference_errors=dict(coefficient=1e-10, se=1e-10, loglik=1e-10), loglik=-10,
              chain=dict(serialized_payload_bytes=100, scheduled_rounds=2), engine_peer_bytes=300,
              engine_rounds=4, preprocessing=dict(backend='MASCOT'))})

    def test_completed_uses_final_counters_once(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            self.fixture(root)
            record = prices.resident_record(root)
            self.assertEqual((record['wall_seconds'], record['core_seconds'], record['peak_rss_bytes']), (21, 17, 101))
            self.assertEqual(record['price']['native_serialized_bytes'], 400)
            self.assertEqual(record['price']['scheduled_rounds'], 6)
            self.assertFalse(record['full_protected_fit'])

    def test_partial_has_no_price(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            self.fixture(root, 'paused')
            self.assertIsNone(prices.resident_record(root)['price'])

    def test_dealer_price_excludes_real_preprocessing(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            self.fixture(root)
            path = root/'fixture/cox-results.json'
            result = json.loads(path.read_text())
            result['fit']['preprocessing']['backend'] = 'dealer'
            path.write_text(json.dumps(result))
            self.assertIn('real engine preprocessing', prices.resident_record(root)['price']['excludes'])

    def test_cancelled_resident_has_no_price(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            self.fixture(root, 'paused')
            (root/'cancel-note.json').write_text(json.dumps(dict(reason='Superseded by a completed trial.')))
            record = prices.resident_record(root)
            self.assertEqual(record['status'], 'cancelled-superseded')
            self.assertIsNone(record['price'])

    def test_missing_reference_is_not_a_completed_price(self):
        with self.assertRaises(ValueError):
            prices.checked_result(dict(certificate=dict(Pass=True, Complete=True)))

    def test_failed_reference_is_not_a_completed_price(self):
        with self.assertRaises(ValueError):
            prices.checked_result(dict(certificate=dict(Pass=True, Complete=True), reference_errors=dict(se=1e-7)))

    def test_overlong_segment_is_not_a_completed_price(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            self.fixture(root)
            path = root/'segment-001.json'
            data = json.loads(path.read_text());data['wall_seconds'] = 900
            path.write_text(json.dumps(data))
            with self.assertRaises(ValueError):
                prices.resident_record(root)


if __name__ == '__main__':
    unittest.main()
