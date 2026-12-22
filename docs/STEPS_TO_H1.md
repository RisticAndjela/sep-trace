# Steps to H1, in plain words

H1 asks: when a lab test was **not measured** in the 24 hours before sepsis,
does that tell us something about sepsis? ("informative missingness")

Run the steps in this order. Only three scripts are needed:

```
01_index.R  ->  02_windows.R  ->  H1_missingness.R
```

`03_features.R` is **not** needed for H1. It makes vital sign summaries for the
older analyses (`H1_trends.R`, `vital_variability.R`, `vital_clusters.R`, `H4_systems.R`,
`H5_external_check.R`). H2 (`H2_timing.R`) and H3 (`H3_imputation.R`) use the same
matched sets as H1 and also need only steps 01 and 02.

All settings live in `R/config.R`. Hours are counted from 0 (the first row of a
patient file is hour 0). A window `[a, b)` means hours a, a+1, ..., b-1; hour b is
**not** included.

---

## Step 1: index (`scripts/01_index.R`)

**In:** every patient file in `data/raw/training_setA/` and `training_setB/`
(one file = one patient, one row = one hour).

**What it does:** reads each file once and writes one summary line per patient:
how many hours the record has, whether `SepsisLabel` is ever 1, and the first
hour where it is 1 (`first_positive`). PhysioNet sets the label to 1 six hours
before real sepsis onset, so `onset = first_positive + 6`. It also notes whether
the label really goes from 0 to 1 inside the record (`observed_transition`);
patients whose very first row is already 1 are marked and later left out.

**Why:** we need to know, for every patient, if and when sepsis started, without
reading all 40,000 files again in later steps. The patient id includes the
hospital (`A_p000001`) because the same file name exists in both hospitals.

**Out:** `data/processed/real/patient_index.rds`, `outputs/real/01_hospital_summary.csv`.

**Settings:** `data_root`, `run_tag`.

## Step 2: matching and windows (`scripts/02_windows.R`)

**In:** the patient index from step 1.

**What it does:** for each sepsis patient (case) it picks the **reference hour**
= onset − gap. With gap 6 this is exactly the first hour the label is 1. The case
window is the 24 hours just before it. Then it draws 2 patients from the **same
hospital** who never had sepsis (controls) and who were still in the ICU up to
that same hour, and gives them the same window. A control is used only once.
Cases are taken in random order with a fixed seed, so the result is always the same.

**Why:** comparing a case only with controls seen at the same ICU hour removes
the effect of "how long the patient has been in the ICU". The window ends before
the reference hour, so nothing from the future is used.

**Lost cases** (hospital A, gap 6, in `02_case_flow.csv`): 1790 cases → 203 have
label 1 already in the first row → 638 do not have 30 hours before onset → 949
eligible → **403 matched**, 546 lost because no two controls were long enough.
Almost no non-sepsis record in hospital A is longer than 59 hours, so cases whose
reference hour is 60 or later cannot be matched. H1 therefore covers sepsis that
starts in roughly the first 2.5 ICU days.

**Out:** `data/processed/real/matches_<hospital>_gap<gap>.rds`,
`outputs/real/02_matches_*.csv`, `outputs/real/02_case_flow.csv`.

**Settings:** `window_hours` (24), `early_gap_hours` (6), `controls_per_case` (2), `seed`,
and `SEPTR$h1$control_followup_hours` (0: a control only has to be in the ICU up to the reference hour).

Many controls leave the ICU soon after the reference hour, when fewer labs may be ordered.
`scripts/H1_robustness.R` therefore also reruns H1 with controls that stay at least 6 h or 12 h
longer. The result stays about the same (see `outputs/real/H1_robustness/H1_robustness.csv`).

## Step 3: H1 (`scripts/H1_missingness.R`)

**In:** the matched sets for hospital A from step 2 and the patient files.

**What it does:** for each person it reads only the 24 window rows. For each of
26 labs it makes a flag: 1 if the lab has no value in those 24 hours, 0 if it was
measured at least once. It also takes age, sex and the mean of 5 vital signs in
the same window. Then a conditional logistic regression compares each case only
with its own 2 controls: first one model per lab (then Benjamini-Hochberg
correction across labs), then one joint test of all labs together, then one
summary score (how many of the 26 labs were not measured, per 5 labs).

**Why:** this tests whether "not measured" carries information beyond the
patient's age, sex and vital signs. With gap 6 the case window has no hour with
label 1, so the label never leaks into the data. `SepsisLabel` is only used to
pick windows and for checks, never as a predictor. Labs that are missing in
under 2% or over 98% of windows are not modelled, because they hardly vary.

**How to read it:** odds ratio (OR) below 1 means a lab that was *not* measured
goes with *lower* odds of sepsis, i.e. sepsis patients were tested more often.

**Out:** `outputs/real/H1_missingness/H1_A_gap6_*` (main) and `H1_A_gap0_*`
(sensitivity: window ends at onset): `_sample.csv`, `_descriptives.csv`,
`_per_lab.csv`, `_tests.csv`, `_not_measured.png`, `_forest.png`.

**Settings:** `SEPTR$h1` in `R/config.R` (hospital, gaps, labs, adjustment
vitals, 2%–98% rule, confidence level, BH, alpha, labs per score step).

**Main result (gap 6):** 390 matched sets used (13 dropped for missing
vital signs). Joint test chi-square 127.0, df 23, p < 0.001. Score OR 0.50
per 5 labs not measured (95% CI 0.41–0.61).
The joint test has df 23 although 24 labs are tested: in this sample HCO3 and
Chloride are missing in exactly the same windows, so the model can only use one of them.

## Checking it works

`tests/test_core.R` runs all steps on the small made-up demo data and checks the
rules above (same hospital, controls never septic, 1 case + 2 controls, no reuse,
exactly 24 rows before the reference hour, no label 1 in gap 6 case windows,
lab flags use only window rows). The demo has no lab values, so the H1 model
itself is tested on simulated data inside the test.
