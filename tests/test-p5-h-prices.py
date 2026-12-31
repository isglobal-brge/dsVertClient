import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

spec = importlib.util.spec_from_file_location("prices", Path(__file__).with_name("p5-h-prices.py"))
prices = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prices)


class Boundary(unittest.TestCase):
    def record(self, root, status="completed", fit=None):
        trial = root / "native-h-test"
        trial.mkdir()
        (trial / "run.log").write_text("")
        binary = root / "test.bin"
        binary.write_bytes(b"test binary fixture")
        resource = trial / "resources.json"
        resource.write_text(json.dumps(dict(status=status, command=[str(binary)])))
        if fit is not None:
            (trial / "fixture").mkdir()
            (trial / "fixture/glmm-results.json").write_text(json.dumps(fit))
        return resource

    def test_failed_or_cancelled_late_output_is_unpriced(self):
        for status in ("failed", "censored-time", "censored-memory"):
            with tempfile.TemporaryDirectory() as root:
                p = self.record(Path(root), status, {"certificate": {"Pass": True, "Complete": True}})
                self.assertIsNone(prices.read_record(p)["price"])
        with tempfile.TemporaryDirectory() as root:
            p = self.record(Path(root), fit={"certificate": {"Pass": True, "Complete": True}})
            (p.parent / "cancel-note.json").write_text(json.dumps(dict(reason="superseded")))
            self.assertIsNone(prices.read_record(p)["price"])

    def test_incomplete_or_uncompared_fit_is_not_a_price(self):
        for fit in ({}, {"certificate": {"Pass": True, "Complete": True}},
                    {"certificate": {"Pass": True, "Complete": True}, "whole_fit_certificate": False}):
            with tempfile.TemporaryDirectory() as root:
                with self.assertRaises(ValueError):
                    prices.read_record(self.record(Path(root), fit=fit))

    def test_completed_cox_uses_input_row_count(self):
        with tempfile.TemporaryDirectory() as root:
            p = self.record(Path(root))
            f = p.parent / "fixture"
            f.mkdir()
            (f / "scale-input.json").write_text(json.dumps(dict(Owners=2, X=[[1, 2]]*3,
                Time=[1, 2, 3], Strata=[1, 1, 1], Status=[1, 0, 1])))
            result = dict(owners=2, certificate=dict(Pass=True, Complete=True),
                reference_errors=dict(coefficient=1e-12), chain=dict(serialized_payload_bytes=5, scheduled_rounds=2),
                engine_peer_bytes=7, engine_rounds=3, preprocessing=dict(backend="MASCOT"))
            (f / "cox-results.json").write_text(json.dumps(dict(scale=result)))
            r = prices.read_record(p)
            self.assertEqual((r["rows"], r["events"], r["price"]["native_serialized_bytes"]), (3, 2, 12))
            self.assertFalse(r["full_protected_fit"])

    def test_preprocessing_requires_all_checks(self):
        with tempfile.TemporaryDirectory() as root:
            p = self.record(Path(root))
            out = Path(root) / "h-test.json"
            out.write_text(json.dumps(dict(whole_preprocessing=True, checks_unchanged=False)))
            with self.assertRaises(ValueError):
                prices.read_record(p)
            out.write_text(json.dumps(dict(whole_preprocessing=True, checks_unchanged=True,
                owners=3, generation_peer_bytes=123, generation_rounds=45)))
            r = prices.read_record(p)
            self.assertEqual(r["scope"], "native-checked-preprocessing")
            self.assertFalse(r["full_protected_fit"])


if __name__ == "__main__":
    unittest.main()
