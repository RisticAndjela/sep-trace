# SepTrace — methodological decisions (draft)

## Observational unit
- One `*.psv` file = one person; one row = one hourly record.
- **Patient**, not hourly row, is the independent unit for control matching.
- `hour` is a zero-based row number. `ICULOS` remains a distinct original variable.

## Clinical onset and time windows
The PhysioNet `SepsisLabel` is already shifted **6 hours earlier** than
Sepsis-3 sepsis onset. If a 0→1 transition occurs at row `t_label` (zero-based),
then reconstructed onset is `t_label + 6`.

- Reference hour = `onset - gap`; window = `[reference - 24, reference)`.
- H1 main analysis uses gap 6: window `[onset - 30, onset - 6)`, which ends at
  the first positive label, so a case window holds no positive label rows.
- H1 sensitivity analysis uses gap 0: window `[onset - 24, onset)`.
- Cases with first row already 1, onset outside observation, or insufficient
  previous hours are excluded from these analyses; report how many.
- Never fill missing pre-admission hours with made-up measurements.

## Negative controls / pseudo-onset
For every case at onset `t`, select two non-sepsis patients from the **same**
hospital with available records up to hour `t`. They receive `pseudo_onset = t`.
Control window: `[t - 24, t)`. Baseline selection does **not reuse controls**.
Controls are sampled reproducibly. This is an initial case-control design,
not the only valid design. Report patients lost for lack of eligible controls.

In hospital A almost no non-sepsis record is longer than 59 hours (99th
percentile 59 h, only 6 records longer), so cases with a reference hour of
60 h or more cannot get two controls and are lost (546 of 949 eligible cases at
gap 6). Matching the latest cases first does not help: it gives the same 403.
H1 therefore describes cases whose sepsis starts within about the first 2.5
ICU days. `scripts/02_windows.R` writes the case flow to `02_case_flow.csv`.

Because control records are short, a control window often ends near ICU
discharge (at gap 6, about 46% of controls leave within 6 h after the
reference hour). Fewer labs may be ordered just before discharge; keep this in
mind when interpreting H1.

Limitations: selecting controls who never develop sepsis may introduce selection
bias; requiring long enough observation favors longer ICU stays. A future
sensitivity analysis should use risk-set sampling (a patient developing sepsis
later may be a control earlier), with a guard interval before that patient's
own shifted positive label. This alternative is **not implemented** yet.

## Analyses
- **H1 (informative missingness):** for each of 26 labs, a flag that is 1 when
  the lab has no value in the 24 h window. Hospital A only. Conditional
  logistic regression with the matched set as stratum, adjusted for age, sex
  and the mean of HR, MAP, Resp, Temp, O2Sat inside the same window. Labs that
  are missing in under 2% or over 98% of windows are not modelled. One model per
  lab with Benjamini-Hochberg correction across the modelled labs, one joint
  likelihood ratio test of all labs against the adjustment-only model, and a
  summary score (number of the 26 labs not measured, per 5 labs).
  OR < 1 means a lab that was not measured goes with lower odds of sepsis,
  i.e. cases were measured more often. Settings: `SEPTR$h1` in `R/config.R`.
  Script: `scripts/H1_missingness.R` (needs only steps 01 and 02).
- **H1 robustness (`scripts/H1_robustness.R`):** 14 fixed variants: gap 0 and
  12 h, window 12 and 36 h, 1 or 3 controls per case, controls that stay 6 or
  12 h after the reference hour, two other control samples (seed + 1, + 2),
  adjustment for age and sex only, and missingness filters 5-95% and 1-99%.
- **H2 (timing and frequency of measurements):** same matched sets, labs and
  filters as H1. For each lab: number of hours with a value in the window
  (log1p), time since the last value before the reference hour looked up over
  the whole stay (log1p), and a trend (hours with a value in the last 6 h minus
  in the first 6 h of the window).
  The baseline adds the number of hours with charted HR, MAP or Resp as a
  charting intensity covariate. Primary test: likelihood ratio test of model B
  (baseline + all H1 flags + summed frequency + mean time since last) against
  model A (baseline + all H1 flags). Secondary: trend beyond B, the timing
  terms without the H1 flags, a joint test of all per-lab frequency and time
  since last terms beyond the H1 flags, and per-lab models with BH. Settings
  `SEPTR$h2`; code `scripts/H2_timing.R` and `R/h2.R`.
- **H2 robustness (`scripts/H2_robustness.R`):** 18 variants: gap, window,
  time since last only inside the window or capped at 48 h, raw counts, a
  binary "measured at least twice", blood draw events instead of lab hours,
  model A with the H1 score, no charting covariate, 1 or 3 controls, other
  control samples, and controls that stay 6 or 12 h.
- **H3 (handling of missing lab values):** labs missing in at most 50% of
  windows (18 labs). The value is the last one in the window, log for skewed
  labs, then z-scored from observed values, so odds ratios are per one SD.
  Six strategies: complete case, median, median with a missing indicator,
  last observation carried forward from the earlier stay (normal value if
  none), a clinical normal value, and multiple imputation by chained equations
  (mice, predictive mean matching, m = 20, outcome included, Rubin's rules).
  One clogit per lab and strategy with BH inside each strategy, plus a joint
  model when complete rows are at least 10 per term. Agreement across
  strategies: sign, BH significance and the ratio of odds ratios to the
  multiple imputation reference (material shift above 1.25). Settings
  `SEPTR$h3`; code `scripts/H3_imputation.R` and `R/h3.R`.
- **H3 robustness (`scripts/H3_robustness.R`):** 17 variants: mean or worst
  value in the window, m = 50, another imputation seed, imputation without
  the outcome, median from controls only, missingness limits 30% and 70%,
  LOCF lookback 24 h, gap 0 and 12 h, 1 or 3 controls, other control samples,
  and controls that stay 12 h.
- Results of H1 to H3: `docs/RESULTS_H1_H3.md`.
- **Legacy vital sign analyses (not part of H1 to H3):** `H1_trends.R` (hourly
  vital sign trajectories with random-intercept mixed models),
  `vital_variability.R` (per-patient slopes, SD and early/late change) and
  `vital_clusters.R` (k-means on slopes from A, transferred to B; clusters are
  *not* diagnoses). They are kept because `H5_external_check.R` repeats them on
  hospital B.
- **H4:** conditional logistic regression with matched strata; compare an
  additive model with an HR×Resp interaction. It estimates associations in
  sampled matched groups, not absolute probabilities of clinical sepsis.
- **H5:** fixed pipeline on B to assess whether A results recur in a separate
  hospital system; inspect signs, effect sizes, uncertainty, sample coverage.

## Missingness, leakage and statistical validity
- Keep coverage of each variable; slope requires >=12/24 observed hourly rows
  (a starting sensitivity threshold, not a clinical norm).
- `SepsisLabel` is used ONLY to define outcome and windows, never as a predictor.
- No post-reference measurements should be included in an analyzed window.
- A is used for method choices. B is reserved for replication; avoid tuning on B.
- A fixed 1:2 case-control selection changes class proportions and cannot
  directly estimate population sepsis prevalence or calibrated risk.
- Mixed-model residual autocorrelation, correlated features, and missingness
  remain methodological limitations; check before claiming final inference.
- Do not use SMOTE to create synthetic physiological trajectories.

## What this skeleton does not claim
The exploratory scripts do not discover biological disease phases by themselves,
do not reconstruct SOFA scores, and do not validate bedside clinical predictions.
