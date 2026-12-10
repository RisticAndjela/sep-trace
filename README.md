# SepTrace

**Temporal physiological patterns preceding sepsis in intensive care patients**

Research project for *Modelovanje podataka u medicini* (R/RStudio).
Current status: **research scaffold**, no real-data results yet.

Repository: https://github.com/RisticAndjela/sep-trace

## Research question

How do physiological trajectories differ before sepsis onset, and which patterns
can be replicated between hospital systems A and B?

| Hypothesis | Method in this starter project |
|---|---|
| **H1** Different pre-onset temporal trajectories | Median hourly trajectories and mixed models: time × sepsis group |
| **H2** Differences in rate and variability | Slopes, SD and early/late change; contrasts within matched groups |
| **H3** Distinct patterns among sepsis cases | K-means on patient-level trajectory features, trained on A |
| **H4** Combined circulatory/respiratory change | Conditional logistic regression with HR×Resp interaction |
| **H5** Replication across hospitals | Freeze analysis choices on A and repeat on B |

The goal is to understand physiological changes; these are exploratory
associations, not a validated early warning system or reconstructed SOFA.

## Setup

1. Install R (recommended >= 4.3) and RStudio.
2. Clone the repository, or unzip this project directly into its root.
3. Open `SepTrace.Rproj` in RStudio.
4. In the RStudio Console, install dependencies:

```r
source("scripts/install_packages.R")
```

5. **Run the synthetic demo** (included; no real patients):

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
  analysis.R        # Functions for H1–H5
scripts/
  01_index.R        # Count patients and validate label transitions
  02_windows.R      # Retrospective and early-aligned 24h windows
  03_features.R     # Patient-level features; hourly long tables
  H1_trends.R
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
 tests/test_core.R
```

## Clinical time alignment

One `.psv` file represents one patient; each row is one hour. PhysioNet's
`SepsisLabel` changes to 1 **six hours ahead of the clinically defined onset**.
For cases with an observed 0→1 transition:

- `t_onset = t_first_positive + 6` (zero-based row index);
- primary window: `[t_onset - 24, t_onset)`;
- earlier sensitivity window: `[t_onset - 30, t_onset - 6)`.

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
