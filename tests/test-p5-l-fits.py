import copy
import importlib.util
import unittest
from pathlib import Path

spec = importlib.util.spec_from_file_location("fits", Path(__file__).with_name("p5-l-fits.py"))
fits = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fits)


class EvidenceTests(unittest.TestCase):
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

    def test_coverage_requires_every_combination(self):
        v = self.fixture()
        v.update(family="binomial", correlation="exchangeable")
        c = fits.state([dict(scope="native-numerical-fit", kind="fitted-gee", result=v)])
        self.assertEqual(len(c["fitted-gee"]["missing"]), 11)
        self.assertEqual(len(c["outer-glmm"]["missing"]), 8)
        self.assertEqual(len(c["outer-pql"]["missing"]), 8)


if __name__ == "__main__":
    unittest.main()
