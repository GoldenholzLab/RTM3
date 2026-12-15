import unittest
from fractions import Fraction as F

import numpy as np
import pandas as pd

import rtm3_fractional_far as far


class FractionalFARTests(unittest.TestCase):
    def test_expected_alarm_budgets(self):
        for k in far.SIZES:
            p = F(k, far.N)
            for name, (h, l) in far.scenarios(k).items():
                mean = p*h + (1-p)*l
                self.assertEqual(mean, p if name in {"subgroup_only", "uniform_lower_mean"} else 1)
                if name == "concentrated":
                    self.assertAlmostEqual(float(p*h), .75, delta=0.000021)
                if name in {"subgroup_only", "all_in_subgroup"}:
                    self.assertEqual(l, 0)

    def test_poisson_bridge_keeps_the_original_grid(self):
        shape = (123, 150)
        extended = sorted([*far.GRID, F(1, 25), F(1, 17), F(11, 10), F(7)])
        counts = far.nested_alarms(shape, 135, extended)
        replay = np.random.default_rng(135)
        daily = np.zeros(shape, dtype=int)
        for a, b in zip(far.GRID, far.GRID[1:]):
            daily += replay.poisson(float(b) - float(a), size=shape)
            np.testing.assert_array_equal(counts[b], far.main.monthly_counts(daily))
        for a, b in zip(extended, extended[1:]):
            self.assertTrue((counts[a] <= counts[b]).all())

    def test_fractional_correction_ties_floor_and_eligibility(self):
        # 0.5 expected alarms/month. B=4 and T=2.5 in row 1,
        # exactly equidistant from 3.25. Row 2 moves strictly closer.
        raw = np.array([[4, 5, 3, 3, 3], [4, 5, 3, 3, 4], [0, 0, 2, 0, 0],
                        [3, 5, 0, 0, 0], [2, 7, 3, 3, 3], [4, 4, 4, 4, 4]])
        reference = np.array([117, 117, 36, 72, 108, 108])
        high = np.array([True, True, True, False, False, False])
        selected, rtm, change = far.evaluate(raw, reference, high, F(1, 60), F(0))
        np.testing.assert_array_equal(selected, [True, True, False, True, False, True])
        np.testing.assert_array_equal(rtm, [False, True, False, False, True, False])
        self.assertTrue(np.isnan(change[2]))
        self.assertEqual(change[0], 37.5)
        self.assertEqual(change[3], 100.)

    def test_bootstrap_counts_repeated_participants(self):
        change = np.array([1., 3., 2., np.nan, 4.])
        for weights in [np.array([0, 2, 1, 1, 1]), np.array([1, 1, 2, 0, 1])]:
            actual = far.weighted_outcomes(np.array([0, 2, 1, 4]), np.array([1, 2]), change, weights)
            ids = np.repeat(np.arange(5), weights)
            selected = ids[ids != 3]
            expected = [100*len(selected)/5, 100*np.isin(selected, [1, 2]).sum()/len(selected),
                        np.median(change[selected])]
            np.testing.assert_allclose(actual, expected)

    def test_released_comparisons_and_differences(self):
        df = pd.read_csv(far.OUTPUT / "outcomes.csv")
        far.verify_replay(df, pd.read_csv(far.ROOT / "results/paired_type3/paired_summary.csv"))
        self.assertEqual(len(df), len(far.GRID)*len(far.SIZES)*8*2)
        self.assertFalse(df.duplicated(["n_high", "grid_FAR", "cohort", "scenario", "correction"]).any())
        high = df[(df.n_high == far.INDEX) & (df.grid_FAR == 1) & (df.cohort == "reselected")]
        for row in pd.read_csv(far.OUTPUT / "contrasts.csv").itertuples():
            value = {"selection": "n_selected", "RTM": "measured_RTM_fraction",
                     "MPC": "MPC_median"}[row.metric]
            factor = {"selection": 100 / far.N, "RTM": 100, "MPC": 1}[row.metric]
            case = high[(high.scenario == row.scenario) & (high.correction == row.correction)]
            base = high[high.scenario == row.comparator]
            self.assertAlmostEqual(row.delta_pp, factor*(case[value].item() - base[value].item()))
        # A 10% subgroup at 1/day has the same mean as the original 0.1/day row.
        uniform = df.query("n_high == 10000 and scenario == 'uniform_lower_mean' and grid_FAR == 1")
        original = df.query("n_high == 10000 and scenario == 'main' and grid_FAR == 0.1")
        for col in ("n_selected", "n_measured_RTM", "MPC_median", "alarms_total"):
            np.testing.assert_array_equal(uniform[col], original[col])


if __name__ == "__main__":
    unittest.main()
