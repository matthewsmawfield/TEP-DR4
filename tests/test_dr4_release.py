"""Guard against errors that either suppress or inflate a model comparison."""
import copy
import json
import unittest
import numpy as np
import pandas as pd

from scripts.verify_release import ROOT, verify_adversary_and_closure, verify_summary
from scripts.utils.epoch_fit import weighted_fit


class ReleaseTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        d = ROOT / "validation"
        cls.data = json.loads(next(d.glob("step_038*json")).read_text())
        cls.d41 = json.loads(next(d.glob("step_041*json")).read_text())
        cls.d42 = json.loads(next(d.glob("step_042*json")).read_text())
        cls.pairs = pd.read_csv(d/"step_038_endpoints.csv")
        cls.bench = pd.read_csv(d/"dr4_benchmark_6228.csv")

    def test_score_changes_in_either_direction(self):
        for delta in (-1.,1.):
            data = copy.deepcopy(self.data)
            data["joint_15bin_and_9bin_models"]["tep_3d_quadrature_oos"]["chi2_15bin_2d_total"] += delta
            with self.assertRaisesRegex(ValueError, "profile score mismatch"):
                verify_summary(data, self.pairs)

    def test_crossed_environment_models(self):
        data = copy.deepcopy(self.data)
        env = data["environment"]["models"]
        env["mond_efe_rar"] = env["newton_thermal"]
        with self.assertRaisesRegex(ValueError, "profile score mismatch"):
            verify_summary(data, self.pairs)

    def test_corrupt_speed_distribution(self):
        data = copy.deepcopy(self.data)
        data["joint_15bin_and_9bin_models"]["quadrature_mix5"]["pred5"][1] *= 1.01
        with self.assertRaisesRegex(ValueError, "profile score mismatch"):
            verify_summary(data,self.pairs)

    def test_missing_grid_cell(self):
        data = copy.deepcopy(self.data)
        del data["joint_15bin_and_9bin_models"]["newton_mix35"]
        with self.assertRaisesRegex(ValueError, "Model set"):
            verify_summary(data,self.pairs)

    def test_wrong_isolation_flags(self):
        pairs = self.pairs.copy()
        pairs.loc[0, ["has_neighbor_100kAU","has_neighbor_250kAU"]] = [True,False]
        with self.assertRaisesRegex(ValueError, "non-nested"):
            verify_summary(self.data, pairs)

    def test_wrong_noise_subtraction(self):
        pairs = self.pairs.copy()
        pairs["sig_any"] = 0.
        with self.assertRaises(AssertionError):
            verify_summary(self.data, pairs)

    def test_weighted_fit(self):
        x = np.arange(10.)
        a = np.column_stack((x, np.ones_like(x)))
        y = 2*x - 3
        y[-1] = 1e5
        fit, residual = weighted_fit(a, y, np.r_[np.ones(9),0.])
        np.testing.assert_allclose(fit,[2.,-3.])
        self.assertLess(abs(residual[:-1]).max(), 1e-12)
        with self.assertRaises(np.linalg.LinAlgError):
            weighted_fit(np.ones_like(a), y, np.ones(10))

    def test_corrupt_benchmark_or_compton_closure(self):
        bench_bad = self.bench.copy()
        bench_bad.loc[0, "dr3_source_id1"] = bench_bad.loc[1, "dr3_source_id1"]
        with self.assertRaisesRegex(ValueError, "benchmark source identifier"):
            verify_adversary_and_closure(self.data, self.d41, self.d42, self.pairs, bench_bad)
        d42_bad = copy.deepcopy(self.d42)
        d42_bad["paper0_thin_disk_audit"]["compton_benchmarks_by_z_pc"]["47"]["lambda_C_kinetic_ref_au"] *= 1.05
        with self.assertRaises(AssertionError):
            verify_adversary_and_closure(self.data, self.d41, d42_bad, self.pairs, self.bench)


if __name__ == "__main__":
    unittest.main()
