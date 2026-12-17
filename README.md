# SepTrace

**Informative missingness of clinical measurements before sepsis in intensive care patients**

Research project for *Modelovanje podataka u medicini* (R/RStudio).
Current status: H1 runs on real data (hospital A). The other scripts are an earlier scaffold.

Repository: https://github.com/RisticAndjela/sep-trace

## Research question

Does the fact that a lab test was *not measured* in the 24 hours before sepsis
carry information about sepsis?

| Hypothesis | Method |
|---|---|
| **H1** Lab missingness is associated with sepsis (informative missingness) | Not-measured indicator per lab in the 24 h window; conditional logistic regression in matched sets (hospital A), BH correction, joint likelihood ratio test, summary score. Script `scripts/H1_missingness.R`, robustness `scripts/H1_robustness.R` |

The scripts below come from an earlier plan (vital sign trends) and are not part of H1.
`H1_trends.R` is the old H1 (vital sign trajectories); it is kept because
`H5_external_check.R` still repeats it on hospital B.

| Older script | Method |
|---|---|
| `H1_trends.R` (old H1) | Median hourly trajectories and mixed models: time × sepsis group |
| **H2** Differences in rate and variability | Slopes, SD and early/late change; contrasts within matched groups |
| **H3** Distinct patterns among sepsis cases | K-means on patient-level trajectory features, trained on A |
| **H4** Combined circulatory/respiratory change | Conditional logistic regression with HR×Resp interaction |
| **H5** Replication across hospitals | Freeze analysis choices on A and repeat on B |

These are associations in matched case-control sets, not a validated early
warning system or reconstructed SOFA.

**Order of steps for H1:** `01_index.R` → `02_windows.R` → `H1_missingness.R`.
`03_features.R` is not needed for H1. See `docs/STEPS_TO_H1.md`.

## Setup

1. Install R (recommended >= 4.3) and RStudio.
2. Clone the repository, or unzip this project directly into its root.
3. Open `SepTrace.Rproj` in RStudio.
4. In the RStudio Console, install dependencies:

```r
source("scripts/install_packages.R")
```

5. **Run the synthetic demo** (included; no real patients). The demo files have no lab
   values, so H1 runs but fits no models there:

```r
Sys.setenv(SEPTR_DATA_ROOT = "data/demo", SEPTR_RUN_TAG = "demo")
source("tests/test_core.R")
source("scripts/run_all.R")
```

6. **Run on actual PhysioNet data** after placing `.psv` files in
   `data/raw/training_setA/` and `data/raw/training_setB/`:

```r
Sys.setenv(SEPTR_DATA_ROOT = "data/raw", SEPTR_RUN_TAG = "real")
source("scripts/run_all.R")
```

Reports and plots are written to `outputs/<run_tag>/`; internal intermediate
`.rds` files to `data/processed/<run_tag>/`. Both directories are ignored by Git.
The full run reads many patient files; try the demo first.

## Project layout

```text
SepTrace.Rproj
R/
  config.R          # Analysis settings
  io.R              # Load PSV and build patient index
  windows.R         # Match 1 case to 2 time-matched controls
  features.R        # 24h summaries, slopes, variation and coverage
  analysis.R        # Functions for the older analyses (not used by H1)
scripts/
  01_index.R        # Count patients and validate label transitions
  02_windows.R      # Match cases to controls, fix 24h windows, case flow table
  H1_missingness.R  # H1: needs only 01 and 02
  H1_robustness.R   # H1 under a fixed list of design variants
  03_features.R     # Vital sign features for the older analyses only
  H1_trends.R       # Old H1 (vital sign trends), used by H5_external_check
  H2_variability.R
  H3_trajectories.R
  H4_systems.R
  H5_external_check.R
  run_all.R
  install_packages.R
data/
  README.md
  raw/               # Download original data locally; ignored by Git
  demo/              # Small SYNTHETIC example; safe to commit
  processed/         # Generated; ignored by Git
outputs/             # Generated; ignored by Git
docs/METHODOLOGY.md
docs/STEPS_TO_H1.md # Plain-language walk through of every step up to H1
tests/test_core.R
```

## Clinical time alignment

One `.psv` file represents one patient; each row is one hour. PhysioNet's
`SepsisLabel` changes to 1 **six hours ahead of the clinically defined onset**.
For cases with an observed 0→1 transition:

- `t_onset = t_first_positive + 6` (zero-based row index);
- reference hour = `t_onset - gap`; window = `[reference - 24, reference)`;
- H1 main analysis: gap 6, so the window ends at the first positive label
  (`[t_onset - 30, t_onset - 6)`) and holds no positive label rows;
- H1 sensitivity analysis: gap 0 (`[t_onset - 24, t_onset)`).

For each case, choose two controls **from the same hospital** without an observed
sepsis label, with enough recorded hours. The controls receive that case's
reference hour as a **pseudo-onset**. It is an alignment point, not a diagnosis.
Controls are not reused in the baseline matching. See `docs/METHODOLOGY.md`
for selection bias, missingness and leakage limitations.

## Clinical dataset and Git

Use the **original PhysioNet/CinC 2019** source:
https://physionet.org/content/challenge-2019/1.0.0/

The dataset is open under CC BY 4.0 with attribution, but committing tens of
thousands of individual `.psv` files into Git is cumbersome. This repository
tracks code and synthetic fixtures, **not** the complete dataset.

Source citation: Reyna et al. (2019/2020), *Early Prediction of Sepsis From
Clinical Data: The PhysioNet/Computing in Cardiology Challenge*.

## Notes

- A and B are **different hospital systems**, not a train/validation/test split.
- Do not use SMOTE or synthetic patient trajectories to make a balanced dataset.
- No future information enters windows; only recorded values at those hours.
- Adjust methods after reviewing data quality and report exclusions.
- All figures/results from `data/demo` are artificial and must not be used in the report.
