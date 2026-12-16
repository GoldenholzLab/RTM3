# RTM3

This simulation study examines how seizure-detector sensitivity and false-alarm rate affect trial eligibility, observed regression to the mean, and apparent placebo response.

The main analysis uses a two-month baseline, a three-month test period, and 30-day months. Eligibility requires at least four seizures/month on average during baseline and at least three in each baseline month. It omits the former 25-day seizure-free-interval rule. No treatment effect is imposed.

## Reproduce the paper and appendix

Use Python 3.12 in a virtual environment:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/reproduce_all.py
```

The last command executes both notebooks. The main-paper notebook calls the canonical analysis, generating 100,000 potential participants, then creates both manuscript figures through shared functions. The Appendix notebook reads that run's aggregate results and embeds all sensitivity analyses, equations, tables, and figures. HTML copies are written to `results/notebooks/` for review without Jupyter.

Use `requirements-reproduction.txt` in place of `requirements.txt` to pin the direct dependencies to the released run. HTML equations use MathJax and may need network access; notebook equations render in Jupyter.

For the analysis alone:

```bash
python reproduce_rtm3.py
python -m unittest discover -s tests -v
```

For a short test run that does not overwrite the paper results:

```bash
python reproduce_rtm3.py --n-patients 1000 --output-dir results_smoke --progress-every 0
```

## Sources and outputs

### R1 results

The [perfect-detector breakdown](results/r1/perfect_detector_rtm.csv) classifies all 35,393 selected participants using equation 6. Each participant appears in one partition row. Summary rows overlap with those groups. The observed RTM total is 13,170 (37.21%).

The revised appendix reports counts and percentages together in [Table 7](results/r1/table_7.csv) and [Table 14](results/r1/table_14.csv). The column headers identify the denominator. [Figure 1](results/r1/figure1_sensitivity_and_FAR_vs_RTM_mpc_ci.png) and the [fixed versus reselected cohort figure](results/r1/appendix_fixed_vs_reselected.png) use a common 0–100% scale. The original run metadata and saved notebook outputs describe the earlier release.

To rebuild these files from the saved results, run the following from the repository root.

```bash
python scripts/perfect_detector_rtm.py > results/r1/perfect_detector_rtm.csv
python - <<'PY'
from pathlib import Path
import rtm3_reporting as report
from reproduce_rtm3 import make_main_figure

out = Path("results/r1")
results = report.load_results()
report.fixed_membership_table(results).to_csv(out / "table_7.csv", index=False)
report.paired_classification_table(report.load_paired_results()).to_csv(out / "table_14.csv", index=False)
make_main_figure(results["primary"], out)
report.comparison_figure(results["cohort"], "cohort_strategy", "Fixed versus reselected cohorts",
                         out / "appendix_fixed_vs_reselected.png")
PY
```

### False alarms concentrated in a subgroup

The [supplement on unequal false-alarm rates](results/fractional_far/README.md) compares the main FAR sweep with a minority experiencing most or all alarms. It separates redistribution at a fixed mean from a lower mean when only that subgroup experiences the stated rate. Run `python rtm3_fractional_far.py` to reproduce Figures 5–6, the full results and paired contrasts without changing the main results.

### Additional paired participant analysis

Reproduce the new measured-versus-latent classification analysis separately:

```bash
python rtm3_paired.py
python scripts/validate_paired_type3.py
python -m unittest discover -s tests -p test_rtm3_paired.py -v
```

The first command reuses the unchanged canonical latent generator, then replays all original nested detector-grid draws before retaining five distinct separate-sweep conditions. It writes only to `results/paired_type3/`; it does not execute the main-paper notebook or overwrite the released aggregate CSVs. The default compressed latent cache is retained in that directory for repeat runs. The summary CSV, compressed selected-participant audit, metadata, and validation report accompany the appendix. The paired analysis retains every participant selected by that condition's primary measured eligibility, including latent-ineligible participants and those with zero true baseline. Its measurement-only category covers the whole measurement/correction pipeline and is not exclusive biological attribution.

To update the appendix from the saved results without running a simulation or touching Word:

```bash
python scripts/build_appendix_notebook.py --execute --kernel-transport inprocess
python scripts/export_appendix.py --html-only --output-dir results/paired_appendix_export
```

The updated appendix HTML embeds its images, CSS, and native MathML and is self-contained. Current user-edited Word files require separate preservation-aware OOXML updates and authoritative Microsoft Word verification.

### Existing analysis files

- `reproduce_rtm3.py`: canonical simulation, eligibility, endpoints, diagnostics, validation, and Figure 1.
- `realSim.py`: unchanged copy of the CHOCOLATE simulator source. Provenance and SHA-256 are recorded in the run metadata.
- `rtm3_reporting.py`: notebook tables, comparison figures, interpretation, and conceptual Figure 2.
- `for_rtm3_paper.ipynb`: executed full reproduction with both manuscript images embedded and the fixed-versus-reselected cohort comparison quoted in the main text.
- `for_appendix_RTM3.ipynb`: executed methodological appendix with every condition, including zero-baseline denominators.
- `appendix_methods.md`: equations and methods used to build the appendix.
- `scripts/build_paper_notebook.py` and `scripts/build_appendix_notebook.py`: notebook builders; pass `--execute` to either.
- `tests/test_reproduce_rtm3.py`: regression tests for shared participant traits, strict RTM ties, reference scales, eligibility, and reproducibility.

The `results/` directory contains primary, interval, correction, selection, fixed-cohort, and additive-threshold CSVs. It also contains PNG/TIFF figures, `rtm3_validation.json`, and `rtm3_run_metadata.json`. Metadata record seeds, software versions, source hashes, output hashes, and simulator provenance. Figure 2 is a conceptual diagram, not an estimated causal model.

The main seed is `20260813`. Detection and false alarms use `20260814` and `20260815`. The five-month trial diary and separate 36-month reference realization share sampled rate, cluster status, cycle frequencies, and amplitudes. Detector conditions share latent participants; detections and false alarms are nested within each sweep. Exact scaled integer comparisons prevent equal-distance RTM ties from being misclassified. Package versions used for the released run are recorded in metadata; different package versions can change pseudorandom results or image rendering.

## Interpretation and sensitivity analyses

The observed-RTM indicator requires baseline above the detector-scale long-term reference and a test period strictly closer to that reference. It does not identify an isolated causal "RTM Type 3" component.

The revised 100,000-participant run gives perfect-detector placebo median percentage change of 14.3%, increasing to 48.1% at 10% sensitivity and 31.2% at one false alarm/day when eligibility is re-evaluated. The rising observed-RTM pattern reverses when the perfect-detector cohort is held fixed. Thus reselection matters to the primary result. Fixed-cohort percentage change is undefined at zero measured baseline; the appendix reports those participants and the valid denominator rather than assigning a pseudocount.

Using raw-count eligibility thresholds with expected alarms added selects exactly the same participants as subtracting expected alarms from counts. The separate monthly thresholds are `3 + 30*FAR`, and the baseline mean threshold is `4 + 30*FAR`. The two-month total equivalent is `8 + 60*FAR`. Outcomes remain corrected in both analyses. This is an equivalent rule, not a more precise false-alarm estimator.

The uncorrected-outcome comparison is different: it uses raw counts and the reference `sensitivity * effective_long_term_frequency + 30*FAR`. Exact oracle removal uses known simulated alarm labels and is not an available correction for unlabeled clinical events.

The original 25-day rule and alternative interval implementations are appendix sensitivities. Daily sampling cannot represent 12-hour or 24-hour within-day cycles. The sweeps vary sensitivity and FAR separately and do not predict outcomes for a specific device at paired operating characteristics.

## Historical files

`old_for_rtm3_paper.ipynb` preserves the previous main notebook. Older notebooks, `rtm_tools*` helpers, and older result files are historical, not canonical reproduction sources. Their computations and figures should not be mixed with this revision.

In the repository, the Word-verified submission files are in `submission/epileptic_disorders/`, with a standalone `Reproducibility/` package. DOCX files preserve live Zotero citations. Citation refreshes, final saves, and page checks were completed in Microsoft Word and Zotero; future document edits require those checks again. The document-revision helpers are archival transformations, separate from the canonical simulation workflow.

## License

See `LICENSE`.
