# When a minority of participants experience most false alarms

**At the same mean false-alarm rate (FAR), the distribution of alarms changed who enrolled and how much apparent improvement we observed.** With a mean of one false alarm per day, the main analysis gave a placebo median percentage change (MPC) of 31.18%. When 10.7% of participants generated about 75% of expected alarms, MPC fell to 1.02% with a common correction and 25.16% with group-specific correction. All changes occurred without treatment.

[Arends et al. (Neurology, 2018)](https://doi.org/10.1212/WNL.0000000000006545) reported that three of 28 participants accounted for 75% of false alarms during nocturnal monitoring. We used those proportions to construct a sensitivity analysis. We did not convert alarms per night into alarms per day or simulate the device's actual performance. Everyone here had the same observation time.

## Same population mean, different distribution

We reused the 100,000 participants, 60-day baseline, 90-day test period, separate 36-month references and 100% sensitivity of the main FAR sweep. Each grid value x runs from 0 to 1 alarm/day in steps of 0.1. We assigned 10,714 participants at random to a higher FAR before applying eligibility. Membership remained fixed across rates and months. The high group's FAR was 7x and the remaining group's FAR was about 0.28x. This gives exactly x on average and 74.998% of the expected alarms in the high group.

We compared two corrections on **identical records**. Under pooled correction we subtracted 30 times the population mean FAR from each monthly count, as in the main paper. Under group-specific correction we subtracted 30 times the participant's assigned rate. This assumes knowledge of each group's rate and membership. Both corrections floor negative counts at zero and leave random alarm variation. We applied the same correction for eligibility and outcomes.

![Selection, observed RTM and placebo MPC at equal mean FAR](figure5_concentrated.png)

**Figure 5.** Blue circles reproduce the main results. The other curves concentrate about 75% of alarms in 10.7% of participants. Panel A shows the percentage of all 100,000 who qualify. Panels B and C use those who qualify at each setting. Error bars are the original pointwise 95% order-statistic intervals for MPC. The horizontal dashed line marks the no-alarm MPC (14.29%).

| At a mean of 1/day | Selected | High group among selected | Observed RTM | Placebo MPC (95% CI) | Measurement-only RTM among selected |
|---|---:|---:|---:|---:|---:|
| Uniform, main analysis | 35,134 | 10.70% | 53.64% | 31.18% (30.43–33.33) | 26.68% |
| 75% concentrated, pooled | 13,275 | 80.71% | 43.28% | 1.02% (0.85–1.22) | 28.21% |
| 75% concentrated, group-specific | 32,315 | 10.57% | 47.82% | 25.16% (24.54–25.82) | 17.72% |
| All alarms concentrated, pooled | 12,210 | 87.75% | 45.36% | 0.57% (0.39–0.74) | 30.74% |
| All alarms concentrated, group-specific | 34,756 | 8.99% | 39.75% | 16.19% (15.38–16.67) | 3.75% |

At the mean of 1/day, subtracting 30 alarms each month leaves roughly 180 excess events per month on average in the high group before flooring. It subtracts about 22 too many in the other group. All 10,714 high-rate participants qualified. Their persistently high counts in both periods dilute percentage reductions. The observed RTM criterion still counts even a small movement toward the true reference. Thus, the low MPC coexists with substantial measurement-only RTM. With pooled correction, observed RTM first fell from 37.21% to 31.59% at 0.1/day and then rose to 43.28% at 1/day.

Compared with the main analysis at 1/day, the pooled differences were −10.36 percentage points for RTM (paired 95% interval −11.33 to −9.44) and −30.16 for MPC (−32.13 to −29.39). With group-specific correction they were −5.82 (−6.38 to −5.26) and −6.02 (−7.61 to −5.23). Repeating the 75% allocation in groups of 10% and 15% gave pooled MPCs of 1.05% and 0.81%, respectively, and group-specific MPCs of 25.00% and 25.93%.

## Only the subgroup experiences the stated FAR

Here the same 10,714 people experience x alarms/day and everyone else experiences zero. The population mean falls to 0.10714x. We included both the main sweep at x and a uniform comparator at the new, lower mean. The pooled correction uses **the lower mean**. The group-specific correction leaves participants without alarms unchanged.

![Selection, observed RTM and placebo MPC when only the subgroup experiences the stated rate](figure6_subgroup.png)

**Figure 6.** The horizontal axis gives the rate in the subgroup. Blue applies that rate to everyone. Purple applies the lower population mean to everyone. The orange and green curves apply x only to the subgroup, with the two corrections defined above. Panel definitions, intervals and the dashed reference line match Figure 5. Small steps can occur as fractional corrections move integer counts across the entry thresholds.

| At x = 1/day | Population mean FAR | Selected | Observed RTM | Placebo MPC (95% CI) |
|---|---:|---:|---:|---:|
| Uniform, main analysis | 1 | 35,134 | 53.64% | 31.18% (30.43–33.33) |
| Uniform at lower mean | 0.10714 | 30,988 | 42.02% | 18.97% (18.53–19.62) |
| Subgroup only, pooled | 0.10714 | 24,870 | 33.27% | 7.65% (7.01–8.13) |
| Subgroup only, group-specific | 0.10714 | 35,390 | 38.85% | 15.56% (14.98–16.36) |

The lower mean alone does not explain the difference. Compared with distributing 0.10714/day uniformly, confining alarms to the subgroup reduced MPC by 11.32 points with pooled correction and 3.41 points with group-specific correction. The scenario in which the subgroup generates all alarms **at the original population mean** instead requires about 9.33 alarms/day in that subgroup at x = 1. This is an extreme sensitivity analysis.

## Endpoints and uncertainty

- Entry requires at least three corrected events in each baseline month and a mean of at least four. No interval rule applies. The fixed comparison retains all 35,393 people eligible without alarms. At a mean of 1/day with 75% concentrated, pooled correction left only 12,275 with a positive baseline in the fixed cohort. All 35,393 contribute to RTM, and only those 12,275 contribute to MPC (8.26%). Group-specific correction left 35,092 with positive baselines (MPC 11.55%).
- Observed regression to the mean (RTM) requires baseline above the participant's true reference and test strictly closer to it. Retaining the paper's true reference under pooled correction means that persistent under- or overcorrection affects classification. Measurement-only RTM means measured RTM without true-count RTM in the same participant. It is an operational classification. Positive MPC indicates a reduction. Each median pools individual changes across eligible participants.
- [Paired contrasts](contrasts.csv) use 2,000 bootstrap replicates at x = 1 and the 10,714-person subgroup size. We resampled all potential participants with replacement within the two strata, using the same indices across scenarios. Each replicate retains each scenario's eligibility decisions and recomputes percentages and medians from those selected. Limits are the 2.5th and 97.5th percentiles of differences. Intervals describe simulation precision conditional on the model and subgroup sizes. They do not capture uncertainty about the reported concentration, correlations with seizure frequency, time-varying errors or clinical effects.

## Reproduction

From the repository root, install the project requirements and run

```bash
python rtm3_fractional_far.py
python -m unittest discover -s tests -p test_rtm3_fractional_far.py -v
```

The default run uses a temporary latent cache and writes only the supplemental outputs here. Use `--output-dir` to compare a new run elsewhere and `--cache` to keep or reuse a compatible latent replay file. [Metadata](metadata.json) records software, seeds, hashes and checks. The script checks the original daily histories and reference totals, replays the original nested daily Poisson increments, and verifies all 11 original FAR rows for both cohort strategies and the paired counts at 0, 0.1 and 1/day. Intermediate rates use conditional binomial splits of monthly Poisson increments. Above 1/day we add independent monthly Poisson increments. This shares the same alarm path across rates. Integer scaling preserves fractional corrections and strict ties.

[All 528 outcomes](outcomes.csv) cover three nested subgroup sizes, 11 grid values, eight scenario/correction combinations and two enrollment strategies. The same random ranks define each subgroup. For high-group proportion p, the rate multipliers relative to the original grid are as follows.

| Scenario | High group | Remaining participants | Population mean |
|---|---:|---:|---:|
| `main` | 1 | 1 | 1 |
| `concentrated` | h | (1 − ph)/(1 − p) | 1 |
| `all_in_subgroup` | 1/p | 0 | 1 |
| `subgroup_only` | 1 | 0 | p |
| `uniform_lower_mean` | p | p | p |

Here h = 7 for the rounded 3/28 group, and h = 0.75/p for the 10% and 15% groups. The uniform scenarios have only one distinct correction. The high-group label there tracks the same randomly assigned people. The `delta_*_pp` columns subtract the original main sweep at the same grid value and cohort strategy. Counts of alarms refer to the full 150 days before selection. Fractions run from 0 to 1, MPC and its limits are percentages, and FARs are daily expectations. The realized alarm totals fluctuate around the design means.
