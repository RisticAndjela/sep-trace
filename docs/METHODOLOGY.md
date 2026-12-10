# SepTrace — methodological decisions (draft)

## Observational unit
- One `*.psv` file = one person; one row = one hourly record.
- **Patient**, not hourly row, is the independent unit for control matching.
- `hour` is a zero-based row number. `ICULOS` remains a distinct original variable.

## Clinical onset and time windows
The PhysioNet `SepsisLabel` is already shifted **6 hours earlier** than
Sepsis-3 sepsis onset. If a 0→1 transition occurs at row `t_label` (zero-based),
then reconstructed onset is `t_label + 6`.

- Primary retrospective 24h window: `[onset - 24, onset)`.
- Early 24h sensitivity window: `[onset - 30, onset - 6)`.
- Cases with first row already 1, onset outside observation, or insufficient
  previous hours are excluded from these analyses; report how many.
- Never fill missing pre-admission hours with made-up measurements.

## Negative controls / pseudo-onset
For every case at onset `t`, select two non-sepsis patients from the **same**
hospital with available records up to hour `t`. They receive `pseudo_onset = t`.
Control window: `[t - 24, t)`. Baseline selection does **not reuse controls**.
Controls are sampled reproducibly. This is an initial case-control design,
not the only valid design. Report patients lost for lack of eligible controls.

Limitations: selecting controls who never develop sepsis may introduce selection
bias; requiring long enough observation favors longer ICU stays. A future
sensitivity analysis should use risk-set sampling (a patient developing sepsis
later may be a control earlier), with a guard interval before that patient's
own shifted positive label. This alternative is **not implemented** yet.

## Analyses
- **H1:** hourly trajectories (`HR`, `MAP`, `Resp`, `O2Sat`); descriptive plots and
  random-intercept mixed models with `relative_hour × is_case` interaction.
- **H2:** per-patient slopes, variability and early/late changes; matched-set
  contrasts, with confidence intervals. The baseline code is an exploratory
  parametric test; verify distributions and perform robust sensitivity tests.
- **H3:** cluster case trajectories using slopes from A; transfer same A
  standardization and centroids to B; clusters are *not* diagnoses.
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
