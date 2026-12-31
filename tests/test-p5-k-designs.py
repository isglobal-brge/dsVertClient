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

    def guarded_cox(self):
        return dict(production_release=False, owners=2, n=120, p=3,
                    whole_fit_certificate=True, admitted=True, guard_integrated=True,
                    M_released=False, guard_k=5, guard_tau="1/2", loglik=-40,
                    reference_method="coxph", reference_errors=dict(coefficient=1e-14, se=1e-14, loglik=1e-13),
                    certificate=dict(Pass=True, Complete=True, Coefficient="1/1000000000000",
                                     StandardError="1/1000000000000", Objective="1/1000000000000"),
                    root_certificate=dict(Contraction="1/10", Coefficient="1/10000000000000000", Radius="1/1000000000000000"),
                    iterations=[dict(guard_pass=True, guard_released_bits=1, M_released=False)])

    def test_guard_required_before_every_fit_release(self):
        m.validate(self.guarded_cox(), "cox")
        for fault in ("absent", "refusal", "inverse"):
            bad = self.guarded_cox()
            if fault == "absent":
                bad["iterations"] = []
            elif fault == "refusal":
                bad["iterations"][0]["guard_pass"] = False
            else:
                bad["iterations"][0]["M_released"] = True
            with self.assertRaises(ValueError):
                m.validate(bad, "cox")

    def test_unguarded_cox_does_not_finish_composition(self):
        records = [dict(scope="native-numerical-fit", kind="cox", result=dict(owners=o, guard_integrated=False)) for o in (2, 3)]
        self.assertIn("not yet complete", m.family_state(records)["Cox"])

    def test_partial_coverage_does_not_finish_multinomial(self):
        one = dict(scope="native-numerical-fit", kind="multinom", result=dict(classes=3, owners=2))
        self.assertIn("not yet complete", m.family_state([one])["Multinomial"])
        records = [dict(scope="native-numerical-fit", kind="multinom", result=dict(classes=k, owners=o)) for k in (3,4) for o in (2,3)]
        self.assertIn("rosters complete", m.family_state(records)["Multinomial"])
        self.assertIn("pending", m.family_state(records)["GLMM"])


if __name__ == "__main__":
    unittest.main()
