"""Ledger boundary checks; synthetic files only, no native computation."""
import json
from pathlib import Path
import runpy
import tempfile
import unittest

read_record = runpy.run_path(str(Path(__file__).with_name("p5-g-prices.py")))["read_record"]


class Prices(unittest.TestCase):
    def fixture(self, root, status, result):
        root = Path(root)
        binary = root / "native.test"
        binary.write_bytes(b"fixture")
        (root / "run.log").write_text("")
        (root / "fixture").mkdir()
        (root / "fixture" / "model-results.json").write_text(json.dumps(result))
        path = root / "resources.json"
        path.write_text(json.dumps(dict(status=status, command=["Rscript", "test.R", str(binary)], workers=1)))
        return path

    def test_failed_late_output_cannot_earn_price(self):
        with tempfile.TemporaryDirectory() as root:
            path = self.fixture(root, "failed", {"certificate": {"Pass": True, "Complete": True}})
            self.assertIsNone(read_record(path)["price"])

    def test_missing_fit_certificate_is_rejected(self):
        with tempfile.TemporaryDirectory() as root:
            path = self.fixture(root, "completed", {"certificate": {"Pass": True}})
            with self.assertRaisesRegex(ValueError, "whole-fit certificate"):
                read_record(path)

    def test_conditional_kernel_never_becomes_a_fit(self):
        with tempfile.TemporaryDirectory() as root:
            path = self.fixture(root, "completed", dict(whole_fit_certificate=False, n=12, owners=3,
                absolute_error_bound="1/1000000000",
                chain=dict(serialized_payload_bytes=100, scheduled_rounds=4)))
            result = read_record(path)
            self.assertEqual(result["scope"], "conditional-laplace-kernel")
            self.assertFalse(result["full_protected_fit"])

    def test_conditional_kernel_needs_its_own_bound(self):
        with tempfile.TemporaryDirectory() as root:
            path = self.fixture(root, "completed", dict(whole_fit_certificate=False))
            with self.assertRaisesRegex(ValueError, "likelihood bound"):
                read_record(path)

    def test_cancellation_overrides_completion(self):
        with tempfile.TemporaryDirectory() as root:
            path = self.fixture(root, "completed", {})
            (Path(root) / "cancel-note.json").write_text(json.dumps(dict(reason="replaced")))
            result = read_record(path)
            self.assertEqual(result["status"], "cancelled-superseded")
            self.assertIsNone(result["price"])


if __name__ == "__main__":
    unittest.main()
