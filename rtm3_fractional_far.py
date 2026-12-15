"""Supplement to RTM3. Run from the repository root with python rtm3_fractional_far.py."""
from __future__ import annotations

import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd

import reproduce_rtm3 as main
from rtm3_paired import (ROOT, array_record, file_hash, load_or_generate_latent,
                         paired_counts, software_record, strict_from_totals)

OUTPUT = ROOT / "results" / "fractional_far"
N = 100_000
INDEX = round(N * F(3, 28))
SIZES = (INDEX, 10_000, 15_000)
GRID = tuple(F(i, 10) for i in range(11))
GROUP_SEED, BRIDGE_SEED, BOOT_SEED = 20260816, 20260817, 20260818


def scenarios(k):
    """High and low rate multipliers relative to the original FAR grid."""
    p = F(k, N)
    # Keep the natural 7-fold rate at 3/28. Balance the tiny rounding
    # remainder in the larger stratum so the population mean is exact.
    high = F(7) if k == INDEX else F(3, 4) / p
    return {
        "main": (F(1), F(1)),
        "concentrated": (high, (1 - p * high) / (1 - p)),
        "all_in_subgroup": (1 / p, F(0)),
        "subgroup_only": (F(1), F(0)),
        "uniform_lower_mean": (p, p),
    }


def nested_alarms(shape, seed, rates):
    """Replay the exact daily grid. Fill in other FARs on the same Poisson path.

    Conditional on the monthly increment between two grid points, the part
    before an intermediate point is binomial. Beyond 1/day, independent
    Poisson increments suffice. No daily endpoint enters this supplement.
    """
    replay = np.random.default_rng(seed)
    bridge = np.random.default_rng(BRIDGE_SEED)
    counts = {F(0): np.zeros((shape[0], main.TOTAL_MONTHS), dtype=np.int32)}
    rates = sorted(set(rates))
    for start, stop in zip(GRID, GRID[1:]):
        daily = replay.poisson(float(stop) - float(start), size=shape).astype(np.int16)
        counts[stop] = counts[start] + main.monthly_counts(daily).astype(np.int32)
        last = start
        for rate in rates:
            if start < rate < stop:
                add = bridge.binomial(counts[stop] - counts[last], float((rate-last)/(stop-last)))
                counts[rate] = counts[last] + add.astype(np.int32)
                last = rate
    last = GRID[-1]
    for rate in rates:
        if rate > 1:
            add = bridge.poisson(float((rate-last)*main.DAYS_PER_MONTH), counts[last].shape)
            counts[rate] = counts[last] + add.astype(np.int32)
            last = rate
    if any(np.any(counts[a] > counts[b]) for a, b in zip(rates, rates[1:])):
        raise AssertionError("Non-nested alarm counts")
    return counts


def evaluate(raw, reference, high, high_far, low_far):
    """Exact rational monthly correction, eligibility and strict RTM (equations 2–6)."""
    # Each participant's counts and reference are in the same integer units.
    h, l = high_far * 30, low_far * 30
    scale = np.where(high, h.denominator, l.denominator).astype(np.int64)
    offset = np.where(high, h.numerator, l.numerator)
    monthly = np.maximum(raw * scale[:, None] - offset[:, None], 0)
    b = monthly[:, :2].sum(axis=1)
    t = monthly[:, 2:].sum(axis=1)
    qualifies = (monthly[:, :2].min(axis=1) >= 3 * scale) & (b >= 8 * scale)
    rtm = strict_from_totals(b, t, reference * scale)
    change = np.full(len(raw), np.nan)
    valid = b > 0
    change[valid] = 100 * (1 - (t[valid] / 3) / (b[valid] / 2))
    return qualifies, rtm, change


def summarize(result, selected, high, fixed, true_rtm):
    current, rtm, change = result
    pairs = paired_counts(rtm[selected], true_rtm[selected])
    median, lo, hi = main.exact_median_interval(change[selected])
    valid = int(np.isfinite(change[selected]).sum())
    return {
        **pairs, "n_high_selected": int((high & selected).sum()),
        "n_currently_eligible": int(current.sum()),
        "n_selected_latent_ineligible": int((selected & ~fixed).sum()),
        "n_valid_MPC": valid, "n_zero_baseline": int(selected.sum()) - valid,
        "MPC_median": median, "MPC_ci_lo": lo, "MPC_ci_hi": hi,
    }


def verify_replay(frame, paired):
    """Stop before writing results if any manuscript comparator changes."""
    cols = {"n_selected": "n_eligible", "n_measured_RTM": "n_observed_RTM",
            "measured_RTM_fraction": "observed_RTM_fraction",
            **{c: c for c in ("MPC_median", "MPC_ci_lo", "MPC_ci_hi", "n_valid_MPC",
                              "n_zero_baseline", "n_currently_eligible")}}
    original = frame.query("scenario == 'main' and n_high == @INDEX")
    for filename, strategies in [
        ("primary", {"reselected": main.RESELECTED_COHORT}),
        ("cohort_sensitivity", {"fixed": main.FIXED_COHORT, "reselected": main.RESELECTED_COHORT}),
    ]:
        source = pd.read_csv(ROOT / f"results/rtm3_{filename}_results.csv")
        for cohort, label in strategies.items():
            expected = source[(source.sweep == "FAR") & (source.cohort_strategy == label)]
            actual = original[original.cohort == cohort]
            np.testing.assert_allclose(actual[["grid_FAR", *cols]], expected[["FAR", *cols.values()]],
                                       atol=1e-10, rtol=0)
    for row in paired[paired.sensitivity == 1].itertuples():
        match = original[(original.cohort == "reselected") & (original.grid_FAR == row.FAR)].iloc[0]
        for c in ("n_both_RTM", "n_measurement_only", "n_latent_only", "n_neither_RTM"):
            np.testing.assert_equal(match[c], getattr(row, c))
    no_alarms = frame[frame.grid_FAR == 0]
    if (no_alarms[list(cols)].nunique() != 1).any() or no_alarms.n_measurement_only.any():
        raise AssertionError("Zero-FAR controls disagree")
    if not (frame.n_valid_MPC + frame.n_zero_baseline == frame.n_selected).all():
        raise AssertionError("MPC denominator error")
    if frame[frame.cohort == "reselected"].n_zero_baseline.any():
        raise AssertionError("Zero baseline passed the entry criteria")


def simulate(arrays, seed):
    daily, reference = arrays["latent_daily"], arrays["long_term_total"]
    truth = main.monthly_counts(daily)
    fixed = main.eligible_mask(truth)
    true_rtm = main.observed_rtm_indicator(truth, reference / 36, 1., long_term_total=reference)
    ranks = np.random.default_rng(GROUP_SEED).permutation(N)
    rates = {x * m for k in SIZES for pair in scenarios(k).values() for m in pair for x in GRID}
    alarms = nested_alarms(daily.shape, seed, rates)
    rows, endpoints = [], {}
    for k in SIZES:
        high = ranks < k
        for x in GRID:
            for name, (a, b) in scenarios(k).items():
                h, l = a*x, b*x
                mean = (k*h + (N-k)*l) / N
                counts = np.where(high[:, None], alarms[h], alarms[l])
                raw = truth + counts
                corrections = {"pooled": (mean, mean)}
                if a != b:
                    corrections["group"] = (h, l)
                for correction, offsets in corrections.items():
                    result = evaluate(raw, reference, high, *offsets)
                    if k == INDEX and x == 1:
                        endpoints[name, correction] = result
                    for cohort, selected in [("reselected", result[0]), ("fixed", fixed)]:
                        rows.append({
                            "n_high": k, "grid_FAR": float(x), "scenario": name,
                            "correction": correction, "cohort": cohort,
                            "mean_FAR": float(mean), "high_FAR": float(h), "low_FAR": float(l),
                            "alarms_high": int(counts[high].sum()), "alarms_total": int(counts.sum()),
                            **summarize(result, selected, high, fixed, true_rtm),
                        })
    frame = pd.DataFrame(rows)
    # Differences always use the same enrollment strategy and original grid point.
    for _, part in frame.groupby(["n_high", "grid_FAR", "cohort"]):
        base = part[part.scenario == "main"].iloc[0]
        for column, factor, key in [
            ("n_selected", 100 / N, "selection"), ("measured_RTM_fraction", 100, "RTM"),
            ("MPC_median", 1, "MPC"), ("measurement_only_fraction_selected", 100, "type3"),
        ]:
            frame.loc[part.index, f"delta_{key}_pp"] = (part[column] - base[column]) * factor
    return frame, endpoints, ranks


def weighted_outcomes(ordered, rtm, change, weights):
    """Selection %, conditional RTM % and ordinary median with integer multiplicities."""
    cumulative = np.cumsum(weights[ordered])
    n = cumulative[-1]
    mid = np.searchsorted(cumulative, [(n - 1) // 2, n // 2], side="right")
    return np.array([100 * n / len(weights), 100 * weights[rtm].sum() / n,
                     change[ordered[mid]].mean()])


def contrasts(endpoints, high, reps=2000):
    """Paired stratified bootstrap of reselected outcomes at the last grid point."""
    rng = np.random.default_rng(BOOT_SEED)
    strata = [np.flatnonzero(high), np.flatnonzero(~high)]
    samples = {}
    for key, (eligible, rtm, change) in endpoints.items():
        ids = np.flatnonzero(eligible)
        samples[key] = (ids[np.argsort(change[ids])], np.flatnonzero(eligible & rtm), change)
    stats = {key: np.empty((reps + 1, 3)) for key in samples}
    weights = np.ones(len(high), dtype=np.int64)
    for i in range(reps + 1):
        if i:
            draws = np.concatenate([rng.choice(ids, len(ids)) for ids in strata])
            weights = np.bincount(draws, minlength=len(high))
        for key, args in samples.items():
            stats[key][i] = weighted_outcomes(*args, weights)
    rows = []
    for name, correction in stats:
        if name in ("main", "uniform_lower_mean"):
            continue
        comparators = ["main", "uniform_lower_mean"] if name == "subgroup_only" else ["main"]
        for comparator in comparators:
            delta = stats[name, correction] - stats[comparator, "pooled"]
            lo, hi = np.quantile(delta[1:], [0.025, 0.975], axis=0)
            for j, metric in enumerate(("selection", "RTM", "MPC")):
                rows.append(dict(n_high=high.sum(), grid_FAR=1.0, scenario=name, correction=correction,
                                 comparator=comparator, metric=metric, delta_pp=delta[0, j],
                                 ci_lo_pp=lo[j], ci_hi_pp=hi[j], replicates=reps))
    return pd.DataFrame(rows)


def figures(frame, output):
    """Match R1 Figure 1 and the appendix's three-column FAR comparison."""
    import matplotlib.pyplot as plt

    data = frame[(frame.n_high == INDEX) & (frame.cohort == "reselected")]
    style = [
        ("#1976B9", "o", "-", "Main analysis"),
        ("#BC5114", "s", "--", "Pooled correction"),
        ("#007A65", "^", "-.", "Group-specific correction"),
        ("#76449B", "D", ":", "Uniform at lower mean"),
    ]
    for name, filename, xlabel in [
        ("concentrated", "figure5_concentrated", "Population mean FAR (alarms/day)"),
        ("subgroup_only", "figure6_subgroup", "FAR in the subgroup (alarms/day)"),
    ]:
        groups = [("main", "pooled"), (name, "pooled"), (name, "group")]
        if name == "subgroup_only":
            groups.append(("uniform_lower_mean", "pooled"))
        fig, axes = plt.subplots(1, 3, figsize=(14, 4.75))
        metrics = [("n_selected", 100/N, "Selected participants (%)"),
                   ("measured_RTM_fraction", 100, "Observed RTM (%)"),
                   ("MPC_median", 1, "Placebo MPC (%)")]
        for letter, ax, (column, factor, ylabel) in zip("ABC", axes, metrics):
            for (line, correction), (color, marker, ls, label) in zip(groups, style):
                part = data[(data.scenario == line) & (data.correction == correction)]
                y = part[column] * factor
                err = None
                if column == "MPC_median":
                    err = np.vstack([y - part.MPC_ci_lo, part.MPC_ci_hi - y])
                ax.errorbar(part.grid_FAR, y, yerr=err, capsize=3.5, elinewidth=1.4,
                            color=color, marker=marker, linestyle=ls, linewidth=2.35,
                            markersize=5.8, markerfacecolor=color if line == "main" else "white",
                            markeredgewidth=1.4, label=label, clip_on=False, zorder=3, barsabove=True)
            ax.set(ylim=(0, 100), yticks=range(0, 101, 20), xticks=np.linspace(0, 1, 6))
            ax.set_title(letter, fontsize=18, weight="bold", pad=8)
            ax.set_ylabel(ylabel, fontsize=14)
            ax.set_xlabel(xlabel, fontsize=13, labelpad=6)
            ax.grid(True, color="#D9D9D9", linestyle="--", alpha=.8)
            ax.spines[["top", "right"]].set_visible(False)
            ax.spines[["bottom", "left"]].set_linewidth(1.4)
            ax.tick_params(labelsize=12)
        axes[-1].axhline(data.loc[data.grid_FAR == 0, "MPC_median"].iloc[0],
                         color="#777777", linestyle="--", linewidth=1.5, zorder=0)
        handles, labels = axes[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="lower center", ncol=len(groups), frameon=False,
                   fontsize=13, handlelength=2.6, columnspacing=1.5)
        fig.subplots_adjust(left=.064, right=.993, top=.89, bottom=.27, wspace=.30)
        fig.savefig(output / (filename + ".png"), facecolor="white", dpi=300)
        plt.close(fig)


def run(output, cache):
    meta = json.loads((ROOT / "results/rtm3_run_metadata.json").read_text())
    if meta["n_patients_per_condition"] != N or list(map(float, GRID)) != meta["FAR_values_per_day"]:
        raise AssertionError("The manuscript design has changed")
    arrays, _ = load_or_generate_latent(cache, meta["latent_seed"], N)
    archived = json.loads((ROOT / "results/paired_type3/paired_metadata.json").read_text())
    hashes = {}
    for key in ["latent_daily", "long_term_total"]:
        record = array_record(arrays[key])
        if record != archived["latent_generation"]["arrays"][key]:
            raise AssertionError(f"{key} differs from the released cohort")
        hashes[key] = record["sha256"]
    frame, endpoints, ranks = simulate(arrays, meta["false_alarm_seed"])
    verify_replay(frame, pd.read_csv(ROOT / "results/paired_type3/paired_summary.csv"))
    output.mkdir(exist_ok=True, parents=True)
    frame.to_csv(output / "outcomes.csv", index=False)
    print(f"Verified the released FAR sweep. Wrote {len(frame)} rows to {output}.", flush=True)
    comparisons = contrasts(endpoints, ranks < INDEX)
    comparisons.to_csv(output / "contrasts.csv", index=False)
    figures(frame, output)
    provenance = {
        "software": software_record(), "participants": N, "n_high": SIZES,
        "seeds": {"latent": meta["latent_seed"], "daily_alarms": meta["false_alarm_seed"],
                  "subgroup": GROUP_SEED, "additional_alarms": BRIDGE_SEED, "bootstrap": BOOT_SEED},
        "array_sha256": {**hashes, "group_ranks": array_record(ranks)["sha256"]},
        "inputs_sha256": {str(f): file_hash(ROOT / f) for f in [
            "realSim.py", "reproduce_rtm3.py", "rtm3_paired.py", "rtm3_fractional_far.py",
            "results/rtm3_primary_results.csv", "results/rtm3_cohort_sensitivity_results.csv",
            "results/paired_type3/paired_summary.csv", "results/rtm3_run_metadata.json",
            "results/paired_type3/paired_metadata.json"]},
        "checks_passed": ["archived daily diaries and long-term totals",
                          "nested alarms", "11 primary and 11 fixed FAR conditions",
                          "3 paired classification tables at full sensitivity",
                          "zero-FAR controls and MPC denominators"],
        "outputs_sha256": {f: file_hash(output / f) for f in [
            "outcomes.csv", "contrasts.csv", "figure5_concentrated.png", "figure6_subgroup.png"]},
    }
    (output / "metadata.json").write_text(json.dumps(provenance, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    parser.add_argument("--cache", type=Path, help="Optional reusable latent_replay.npz path")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        run(args.output_dir, args.cache or Path(tmp) / "latent_replay.npz")
