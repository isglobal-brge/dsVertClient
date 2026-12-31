"""A partial fit or a missing reference component cannot complete the J gate."""
import copy
from pathlib import Path
import runpy
import unittest

check = runpy.run_path(str(Path(__file__).with_name("p5-j-designs.py")))["check_result"]


class DesignEvidence(unittest.TestCase):
    def setUp(self):
        self.result = dict(
            family="gaussian-general-slope", n=240, owners=3,
            production_release=False, whole_fit_certificate=True,
            certificate=dict(Pass=True, Complete=True, Coefficient="1/10000000000",
                             StandardError="1/10000000000", Objective="1/10000000000"),
            root_certificate=dict(Contraction="1/100", Coefficient="1/1000000000000", Radius="1/10000000000"),
            reference_errors=dict(coefficient=1e-12, variance=1e-12, se=1e-12, loglik=1e-12),
            loglik=-20, reference_method="independently refined lmer",
            unrefined_lmer_errors=dict(coefficient=1e-7, variance=1e-7, se=1e-7, loglik=1e-7))

    def test_complete_qualified_reference(self):
        check(self.result)

    def test_missing_component_or_incomplete_proof(self):
        for component in ("coefficient", "variance", "se", "loglik"):
            value = copy.deepcopy(self.result)
            del value["reference_errors"][component]
            with self.assertRaises(ValueError):
                check(value)
        self.result["certificate"]["Complete"] = False
        with self.assertRaises(ValueError):
            check(self.result)

    def test_failing_bounds_cannot_be_overridden_by_pass_flag(self):
        self.result["certificate"]["Coefficient"] = "1/1000"
        with self.assertRaises(ValueError):
            check(self.result)

    def test_nonfinite_reference_or_unproved_root(self):
        self.result["reference_errors"]["se"] = float("nan")
        with self.assertRaises(ValueError):
            check(self.result)
        self.result["reference_errors"]["se"] = 0
        self.result["root_certificate"]["Contraction"] = "1"
        with self.assertRaises(ValueError):
            check(self.result)

    def test_gaussian_evidence_cannot_complete_nonlinear_family(self):
        self.result["family"] = "binomial-general-slope"
        with self.assertRaises(ValueError):
            check(self.result)


if __name__ == "__main__":
    unittest.main()
