import copy
import importlib.util
from pathlib import Path
import unittest

spec = importlib.util.spec_from_file_location("step_k", Path(__file__).with_name("p5-k-designs.py"))
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)


class EvidenceTests(unittest.TestCase):
    def working(self):
        return dict(production_release=False, owners=2, n=120, p=2, whole_fit_certificate=False, guard_integrated=False,
                    numerical_certificate_scope="conditional working solve", released_group_values=False,
                    reference_method="R conditional solve", reference_errors=dict(working_coefficient=1e-14, working_covariance=1e-14),
                    absolute_error_bounds=["1/1000000000000"]*4)

    def test_kernel_is_conditional(self):
        m.validate(self.working(), "working")
        bad = self.working()
        bad["whole_fit_certificate"] = True
        with self.assertRaises(ValueError):
            m.validate(bad, "working")

    def test_missing_component(self):
        bad = self.working()
        del bad["reference_errors"]["working_covariance"]
        with self.assertRaises(ValueError):
            m.validate(bad, "working")

    def test_missing_bound(self):
        bad = self.working()
        bad["absolute_error_bounds"].pop()
        with self.assertRaises(ValueError):
            m.validate(bad, "working")

    def test_no_production_or_group_release(self):
        for field in ("production_release", "released_group_values"):
            bad = self.working()
            bad[field] = True
            with self.assertRaises(ValueError):
                m.validate(bad, "working")

    def test_partial_coverage_does_not_finish_multinomial(self):
        one = dict(scope="native-numerical-fit", kind="multinom", result=dict(classes=3, owners=2))
        self.assertIn("not yet complete", m.family_state([one])["Multinomial"])
        records = [dict(scope="native-numerical-fit", kind="multinom", result=dict(classes=k, owners=o)) for k in (3,4) for o in (2,3)]
        self.assertIn("rosters complete", m.family_state(records)["Multinomial"])
        self.assertIn("pending", m.family_state(records)["GLMM"])


if __name__ == "__main__":
    unittest.main()
