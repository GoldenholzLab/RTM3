"""Check the perfect-detector breakdown, including strict ties in equation 6."""
import csv
from pathlib import Path
import unittest

import numpy as np

from scripts.perfect_detector_rtm import analyze, classify


class PerfectDetectorTests(unittest.TestCase):
    def test_partition_and_crossing_boundaries(self):
        # Reference 5 per month. A fall from 6 to 4 is an exact distance tie.
        baseline = np.array([4, 4, 5, 6, 6, 6, 6, 6])
        # A three-month total of 14 crosses the reference and ends closer.
        test_totals = np.array([15, 18, 12, 15, 14, 12, 9, 18])
        partition, summaries = classify(baseline * 2, test_totals, np.full(8, 180))
        np.testing.assert_array_equal(list(partition.values()), np.eye(8, dtype=bool))
        np.testing.assert_array_equal(summaries["Observed RTM"],
                                      [False, False, False, True, True, False, False, False])

    def test_saved_breakdown_matches_participant_records(self):
        results = Path(__file__).resolve().parents[1] / "results"
        with (results / "r1/perfect_detector_rtm.csv").open(newline="") as handle:
            saved = list(csv.reader(handle))[1:]
        self.assertEqual(saved, [list(map(str, row)) for row in analyze(results)])
        self.assertEqual(sum(int(row[2]) for row in saved if row[0] == "partition"), 35393)
