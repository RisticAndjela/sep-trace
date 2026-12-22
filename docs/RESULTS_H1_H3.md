# Results of H1 to H3

All numbers come from the CSV files written by the scripts to `outputs/real/`
(hospital A, PhysioNet/CinC 2019 data). Methods are described in
`docs/METHODOLOGY.md` and settings are in `R/config.R`. Odds ratios (OR) come
from conditional logistic regression within matched sets; they are
associations, not causal effects.

## Sample

| | Value | File |
|---|---|---|
| Patients in hospital A | 20,336 (1,790 ever septic) | `01_hospital_summary.csv` |
| Cases with a 0 to 1 label transition and a full window, gap 6 h | 949 | `02_case_flow.csv` |
| Matched to 2 never-septic controls | 403 (546 lost: not enough controls long enough) | `02_case_flow.csv` |
| Used after removing missing covariates | 390 sets, 390 cases, 759 controls | `H1_missingness/H1_A_gap6_sample.csv` |
| Gap 0 h | 1,064 eligible, 469 matched, 454 sets used | `02_case_flow.csv` |

Almost no control in hospital A stays longer than 59 h (99th percentile), so
the results describe sepsis that starts within about the first 2.5 ICU days.

## H1: informative missingness

Files: `outputs/real/H1_missingness/H1_A_gap6_*.csv`.

- 24 of 26 labs fall inside the 2-98% missingness filter.
- **Joint likelihood ratio test** of all not-measured flags against age, sex
  and vital sign means: chi-square 127.0, df 23, p = 2.2e-16. Chloride is
  aliased with HCO3 because the two are always measured together.
- **Summary score:** OR 0.50 (95% CI 0.41-0.61) per 5 labs not measured.
- **14 labs significant after BH, all with OR < 1:** a lab that was not
  measured goes with lower odds of sepsis, i.e. cases were measured more
  often. Examples: FiO2 0.36, BaseExcess 0.41, Lactate 0.43, PaCO2 0.43,
  Calcium 0.34, Phosphate 0.31, Magnesium 0.34, Glucose 0.25.
- FiO2 is not measured in 25% of case windows and 48% of control windows
  (`H1_A_gap6_descriptives.csv`).
- Gap 0 h: chi-square 160.4, df 24, p = 3.8e-22; score OR 0.51 (0.43-0.62).

**Robustness** (`outputs/real/H1_robustness/H1_robustness.csv`, 14 variants)

| Variant | Sets | Chi-square (df) | p | Score OR | Significant labs |
|---|---|---|---|---|---|
| main | 390 | 127 (23) | 2.2e-16 | 0.50 | 14 |
| gap 0 h | 454 | 160 (24) | 3.8e-22 | 0.51 | 12 |
| gap 12 h | 362 | 112 (23) | 1.2e-13 | 0.47 | 8 |
| window 12 h | 615 | 200 (24) | 1.2e-29 | 0.85 | 10 |
| window 36 h | 240 | 58 (16) | 1.1e-6 | 0.54 | 8 |
| 1 control per case | 380 | 110 (17) | 1.5e-15 | 0.43 | 11 |
| 3 controls per case | 389 | 144 (22) | 7.6e-20 | 0.47 | 11 |
| controls stay 6 h after reference | 343 | 104 (23) | 2.5e-12 | 0.49 | 12 |
| controls stay 12 h after reference | 286 | 88 (23) | 1.4e-9 | 0.51 | 11 |
| other control sample 1 | 390 | 116 (24) | 5.7e-14 | 0.47 | 18 |
| other control sample 2 | 390 | 145 (25) | 6.1e-19 | 0.44 | 11 |
| adjust age and sex only | 390 | 136 (23) | 4.9e-18 | 0.49 | 14 |
| labs 5 to 95 percent missing | 390 | 122 (14) | 2.3e-19 | 0.50 | 11 |
| labs 1 to 99 percent missing | 390 | 131 (25) | 2.5e-16 | 0.50 | 14 |

The joint test is significant in all 14 variants, and every significant lab
in every variant has OR < 1. The number of significant labs depends on the
control sample (11 to 18), so the joint test and the direction are the
stable findings.

## H2: timing and frequency of measurements

Files: `outputs/real/H2/H2_A_gap6_*.csv`.

| Test | Chi-square | df | p |
|---|---|---|---|
| primary: frequency and time since last beyond the H1 flags | 3.73 | 2 | 0.155 |
| trend beyond model B | 2.64 | 1 | 0.104 |
| H1 flags beyond baseline | 123.3 | 23 | 1.0e-15 |
| frequency and time since last beyond baseline without the H1 flags | 48.0 | 2 | 3.7e-11 |
| all per-lab frequency and time since last terms beyond the H1 flags | 92.2 | 48 | 1.3e-4 |

- Summed over labs, timing adds nothing reliable beyond the H1 flags. On its
  own it carries signal (summed frequency OR 1.57 per SD, 1.28-1.93), but it
  overlaps with the H1 information.
- Per lab, timing does add information; 10 labs are significant after BH:
  - BUN, HCO3, Chloride, Creatinine, WBC, Magnesium: more frequent
    measurement in cases (frequency OR 1.27-1.47 per SD).
  - FiO2, PaCO2, BaseExcess, pH: shorter time since last measurement in
    cases (OR 0.41-0.70 per SD). Median time since last FiO2 is 3 h in
    cases and 22 h in controls.
- Gap 0 h: primary p = 0.035, per-lab joint p = 2.2e-6, 14 labs significant.
- Models with all H1 flags report "beta may be infinite" (quasi-separation of
  some flag combinations). The tests remain usable; single coefficients from
  those models are not interpreted.

**Robustness** (`outputs/real/H2_robustness/H2_robustness.csv`, 18 variants)

- The primary test is significant in 7 of 18 variants: gap 0, window 12 h,
  window 36 h, blood draw events, 3 controls, and both other control samples.
- The per-lab joint test is significant in 17 of 18 variants; the exception is
  1 control per case (p = 0.31).
- When controls must stay 12 h after the reference hour, the primary p is
  0.87 and only FiO2 and PaCO2 remain significant per lab.

## H3: handling of missing lab values

Files: `outputs/real/H3/H3_A_gap6_*.csv`.

- 18 labs are missing in at most 50% of windows and are modelled.
- 3 labs change BH significance across the six strategies (FiO2, Calcium,
  Creatinine); no lab is significant in opposite directions; 15 labs are
  significant under no strategy.
- One material shift (ratio to the multiple imputation OR above 1.25): FiO2.
  The largest ratio between strategies is 1.36 (FiO2); the median over labs
  is 1.03.

| Lab | Complete case | Median | Median + indicator | LOCF | Normal value | Multiple imputation |
|---|---|---|---|---|---|---|
| FiO2 | 1.04 | 1.26* | 1.11 | 1.26* | 1.42* | 1.11 |
| Calcium | 0.95 | 0.93 | 0.93 | 0.80* | 0.79* | 0.92 |
| Creatinine | 1.21 | 1.23* | 1.22 | 1.21* | 1.23* | 1.22 |

OR per SD; * BH q < 0.05 within the strategy.

- Normal value and LOCF imputation insert values that differ systematically
  from the observed ones, and do so more often in controls, because controls
  are missing the lab more often (H1). FiO2 is missing in 25% of case and 48%
  of control windows; Calcium in 9% and 21%.
- Creatinine is a borderline q value: the OR is almost the same under every
  strategy.
- The joint complete case model has only 334 rows in 60 sets and gives
  implausible estimates (BaseExcess OR 74).
- Gap 0 h: 2 labs change significance, none in opposite directions; HCO3,
  BUN, Creatinine and WBC are significant under all six strategies.

**Robustness** (`outputs/real/H3_robustness/H3_robustness.csv`, 17 variants)

- 1 to 5 labs change significance in every variant, and no lab is ever
  significant in opposite directions.
- FiO2 changes in all 16 variants where it is modelled (OR ratio 1.31-1.69),
  Calcium in 14 of 17, and Creatinine in 10.
- With the 70% missingness limit, Lactate behaves like FiO2 (ratio 1.39).
- m = 50, another imputation seed, the median from controls only and a 24 h
  LOCF lookback give the same labs as the main analysis.

## Summary

1. Whether a lab was measured carries information about sepsis (H1), and the
   result is stable across all design variants.
2. Timing and frequency add information per lab but not reliably when summed
   over labs (H2), and part of that signal depends on controls being close to
   discharge.
3. Because missingness depends on the group, simple imputation (normal value,
   LOCF) can create spurious significance for labs that are often missing
   (H3). Directions never reverse.

Limitations: one hospital, early sepsis only, never-septic controls,
controls often close to ICU discharge, 1:2 sampling gives no absolute risk.
