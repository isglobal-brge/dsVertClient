import copy
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

spec = importlib.util.spec_from_file_location("fits", Path(__file__).with_name("p5-l-fits.py"))
fits = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fits)


class EvidenceTests(unittest.TestCase):
    def test_reference_retry_preserves_evidence_and_cost(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "fixture").mkdir()
            (root / "reference").mkdir()
            original = dict(status="failed", command=["Rscript", "driver.R", "binary", "fixture", "glmm"],
                            workers=1, nice=10, affinity=[0], peak_rss_bytes=100,
                            wall_seconds=700, core_seconds=680, watchdog_sha256="watch", script_sha256="first")
            retry = dict(original, status="completed", command=original["command"]+["reference-only"],
                         wall_seconds=2, core_seconds=1, script_sha256="second")
            (root / "resources.json").write_text(json.dumps(original))
            (root / "reference" / "resources.json").write_text(json.dumps(retry))
            for name in ("input.json", "output.json"):
                (root / "fixture" / name).write_text("{}")
            (root / "fixture" / "native.log").write_text("native test\nPASS\n")
            names = ("resources.json", "fixture/input.json", "fixture/output.json", "fixture/native.log")
            (root / "reference-source.json").write_text(json.dumps({n: fits.digest(root/n) for n in names}))
            value = fits.reference_completion(root, original)
            self.assertEqual(value["wall_seconds"], 702)
            self.assertEqual(value["core_seconds"], 681)
            self.assertEqual(value["original_status"], "failed")
            (root / "fixture" / "output.json").write_text("changed")
            with self.assertRaises(ValueError):
                fits.reference_completion(root, original)

    def fixture(self):
        return dict(production_release=False, owners=2, n=120, whole_fit_certificate=True,
                    certificate=dict(Pass=True, Complete=True, Coefficient="1/10000000000", StandardError="1/10000000000", Objective="0"),
                    reference_errors=dict(coefficient=0, alpha=0, scale=0, se=0), reference_method="independent R reference",
                    released_cluster_values=False, public_structure=True, alpha=[.1], scale=1, objective_defined=False,
                    root_certificate=dict(Contraction="1/4", Coefficient="1/10000000000", Radius="1/1000000000"))

    def test_complete_fit(self):
        fits.validate(self.fixture(), "fitted-gee")

    def test_conditional_is_not_a_fit(self):
        v = self.fixture()
        v["whole_fit_certificate"] = False
        with self.assertRaises(ValueError):
            fits.validate(v, "fitted-gee")

    def test_missing_correlation_comparison(self):
        v = self.fixture()
        del v["reference_errors"]["alpha"]
        with self.assertRaises(ValueError):
            fits.validate(v, "fitted-gee")

    def test_bound_and_reference_error(self):
        for field in ("certificate", "reference_errors"):
            v = self.fixture()
            v[field]["Coefficient" if field == "certificate" else "coefficient"] = "1/100" if field == "certificate" else .01
            with self.assertRaises(ValueError):
                fits.validate(v, "fitted-gee")

    def test_no_production_or_cluster_promotion(self):
        for key in ("production_release", "released_cluster_values"):
            v = self.fixture()
            v[key] = True
            with self.assertRaises(ValueError):
                fits.validate(v, "fitted-gee")

    def pql_fixture(self):
        value = self.fixture()
        value.update(released_group_values=False, sequence_certificate=True,
                     initial_glm_certificate=value["root_certificate"], initial_coefficients=[0,0], initial_reference_error=0,
                     reference_errors=dict(coefficient=0, variance=0, se=0),
                     sequence_reference_errors=dict(coefficient=0, variance=0, criterion=0),
                     iterations=[dict(working_fit_certificate=True, stopping_decision_certified=True,
                                      root_certificate=value["root_certificate"], stopped=True,
                                      criterion_lower="-1/4", criterion_upper="-1/8")])
        return value

    def test_complete_pql_sequence(self):
        fits.validate(self.pql_fixture(), "outer-pql")

    def test_pql_missing_reference_sequence(self):
        value = self.pql_fixture()
        del value["sequence_reference_errors"]
        with self.assertRaises(ValueError):
            fits.validate(value, "outer-pql")

    def test_pql_unresolved_or_missing_stop(self):
        for fields in (dict(criterion_lower="-1/8", criterion_upper="1/8"),
                       dict(criterion_lower="1/8", criterion_upper="1/4", stopped=False)):
            value = self.pql_fixture()
            value["iterations"][0].update(fields)
            with self.assertRaises(ValueError):
                fits.validate(value, "outer-pql")

    def test_coverage_requires_every_combination(self):
        v = self.fixture()
        v.update(family="binomial", correlation="exchangeable")
        c = fits.state([dict(scope="native-numerical-fit", kind="fitted-gee", result=v)])
        self.assertEqual(len(c["fitted-gee"]["missing"]), 11)
        self.assertEqual(len(c["outer-glmm"]["missing"]), 8)
        self.assertEqual(len(c["outer-pql"]["missing"]), 8)


if __name__ == "__main__":
    unittest.main()
