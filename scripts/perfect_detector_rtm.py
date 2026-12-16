"""Describe equation 6 in the released perfect-detector cohort.

Run python scripts/perfect_detector_rtm.py from the repository. The CSV on
stdout uses all selected participants as the denominator. The partition rows
are mutually exclusive. The extra summaries overlap with those rows.
"""
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np


def classify(baseline_total, test_total, long_term_total):
    # Express all three monthly means in units of 1/36 seizure per month.
    # B, T and R cover 2, 3 and 36 months, respectively. No rounding.
    b = 18 * np.asarray(baseline_total, dtype=np.int64)
    t = 12 * np.asarray(test_total, dtype=np.int64)
    r = np.asarray(long_term_total, dtype=np.int64)
    closer = abs(t - r) < abs(b - r)
    above = b > r
    cross = above & (t < r)
    partition = {
        "Below reference then closer": (b < r) & closer,
        "Below reference then equally far or farther": (b < r) & ~closer,
        "Baseline equals reference": b == r,
        "Observed RTM ending at or above reference": above & closer & (t >= r),
        "Observed RTM ending below reference": cross & closer,
        "Above reference then equal distance below": cross & (r - t == b - r),
        "Above reference then farther below": cross & (r - t > b - r),
        "Above reference then unchanged or higher": above & (t >= b),
    }
    summaries = {
        "Above reference then higher than baseline": above & (t > b),
        "All baselines below reference": b < r,
        "Below reference then exactly at reference": (b < r) & (t == r),
        "Observed RTM": above & closer,
        "Above reference then equally far or farther below": cross & ~closer,
    }
    return partition, summaries


def analyze(results):
    folder = results / "paired_type3"
    archive = folder / "paired_selected_participants.npz"
    metadata = json.loads((folder / "paired_metadata.json").read_text())
    if hashlib.sha256(archive.read_bytes()).hexdigest() != metadata["artifact_sha256"][archive.name]:
        raise ValueError("Participant archive differs from the paired release.")
    with np.load(archive, allow_pickle=False) as data:
        keep = (data["sensitivity_tenths"] == 10) & (data["FAR_tenths"] == 0)
        ids = data["participant_id"][keep]
        counts = data["measured_monthly"][keep]
        if len(np.unique(ids)) != len(ids) or not np.array_equal(counts, data["true_monthly"][keep]):
            raise ValueError("Expected unique participants with error-free measurements.")
        baseline = counts[:, :2].sum(axis=1)
        test = counts[:, 2:].sum(axis=1)
        if counts.shape[1] != 5 or (counts[:, :2] < 3).any() or (baseline < 8).any():
            raise ValueError("Unexpected trial duration or monthly eligibility.")
        partition, summaries = classify(baseline, test, data["long_term_total"][keep])
        if not np.all(sum(partition.values()) == 1):
            raise ValueError("Each participant must belong to exactly one group.")
        if not np.array_equal(summaries["Observed RTM"], data["measured_RTM"][keep]):
            raise ValueError("Equation 6 disagrees with the participant records.")
    with (results / "rtm3_primary_results.csv").open(newline="") as f:
        controls = [row for row in csv.DictReader(f)
                    if float(row["sensitivity"]) == 1 and float(row["FAR"]) == 0]
    if len(controls) != 2 or any(int(row["n_eligible"]) != len(ids) or
                                 int(row["n_observed_RTM"]) != summaries["Observed RTM"].sum()
                                 for row in controls):
        raise ValueError("Counts disagree with the primary perfect-detector results.")
    for kind, groups in (("partition", partition), ("summary", summaries)):
        for label, mask in groups.items():
            yield kind, label, int(mask.sum()), len(ids), f"{100 * mask.mean():.2f}"


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("group_type", "group", "n", "n_selected", "percent_of_selected"))
    writer.writerows(analyze(Path(__file__).resolve().parents[1] / "results"))
