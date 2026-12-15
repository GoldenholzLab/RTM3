"""Check the denominators and rounding in the two count tables in the R1 appendix."""
from pathlib import Path
import unittest

import rtm3_reporting as reporting


RESULTS = Path(__file__).resolve().parents[1] / "results"


class AppendixPercentageTests(unittest.TestCase):
    def test_fixed_cohort_and_population_percentages(self):
        results = reporting.load_results(RESULTS)
        table = reporting.fixed_membership_table(results).set_index("Condition")
        self.assertEqual(table.loc["Sensitivity 10%"].tolist(), [
            "35393 (35.39%)", "2180 (6.16%)", "33213 (93.84%)", "2180 (2.18%)",
        ])
        self.assertEqual(table.loc["FAR 1.0/day"].tolist(), [
            "35393 (35.39%)", "24042 (67.93%)", "11351 (32.07%)", "35134 (35.13%)",
        ])
        # The final column must agree with selection in Table 3 at every setting.
        primary = results["primary"]
        for label, row in zip(reporting.condition_labels(primary), primary.itertuples()):
            self.assertEqual(table.loc[label].iloc[-1],
                             f"{row.n_eligible} ({100 * row.eligibility_fraction:.2f}%)")

    def test_classifications_use_all_selected_in_each_condition(self):
        paired = reporting.load_paired_results(RESULTS / "paired_type3")
        table = reporting.paired_classification_table(paired)
        self.assertEqual(table.iloc[0, 1:].tolist(), [
            "2180 (2.18%)", "1124 (51.56%)", "280 (12.84%)", "134 (6.15%)", "642 (29.45%)",
        ])
        self.assertEqual(table.iloc[2, 1:].tolist(), [
            "35393 (35.39%)", "13170 (37.21%)", "0 (0.00%)", "0 (0.00%)", "22223 (62.79%)",
        ])
        self.assertEqual(table.iloc[-1, 1:].tolist(), [
            "35134 (35.13%)", "9470 (26.95%)", "9375 (26.68%)", "2174 (6.19%)", "14115 (40.17%)",
        ])
