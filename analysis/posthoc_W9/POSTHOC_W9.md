# POSTHOC_W9: plan for the post hoc analyses A, F, G, H of paper F

Written 2026-12-22 09:24 UTC by Claude Opus 5.6 (model ID claude-opus-5-6), before any of the new variables below was extracted for any
analysed case. Post hoc and descriptive: the full-cohort results (A3) were already known when this was written.

## 0. What was seen before writing
- All A3 results (raw S_IIIn 0.796 [0.748, 0.843]; demographics 0.790, combined 0.879, delta +0.088 [0.059, 0.121]; settings in
  both models +0.082 [0.051, 0.115]).
- VitalDB /trks (2026-12-22, sha256 82b31333...ffd0): number of cases per Primus track name. No outcome was joined.
- Units and value lists of the timing tracks in 39 method-development cases (dev_ids_all.json), which are excluded from every
  analysis. Grades were not looked at.
- 20 cases of cache_check.json re-extracted with the unchanged features_F_v11.py and vitaldb 1.7.2: status identical, features equal
  to <= 4e-15. No new variable was computed in them.
- FULL_COHORT_PLAN.md section 9 and analyse_full.py: the bootstrap resamples fixed out-of-fold predictions; it does not refit.

## 1. Track names (confirmed in /trks)
| Quantity | Track | Unit | Cases with the track |
|---|---|---|---|
| Set inspiratory time Ti | Primus/SET_INSP_TM | s | 5,980 |
| Set rate | Primus/SET_RR_IPPV | /min | 5,980 |
| Inspiratory pause | Primus/SET_INSP_PAUSE | % (of Ti) | 5,964 |
| PEEP (measured) | Primus/PEEP_MBAR | mbar | 5,999 |
Primus/SET_INTER_PEEP is not used. The pause is stored in % of Ti, so **Ti already includes the pause** and nothing is added to it.
The pause is reported but enters no formula and no model.

## 2. Population and window
- The 4,242 A3 usable adults of full_cohort_features_A3.csv (sha256 56d6e6ab...d248; usable_primary, not is_dev, age >= 18).
  Discrimination: moderate+ (Moderate, MixSev; 120) vs Normal (3,562). Mild and Restrictive are used only in Table I.
- Window as in features_F_v11.py: max(anestart + 15 min, 0) to min(opstart, anestart + 60 min).
- The loaded track list is the frozen list plus SET_RR_IPPV and SET_INSP_PAUSE. **Extraction gate:** the frozen S_IIIn, breath count,
  rate, TV and PIP recomputed in the same pass must equal the A3 file for every case (absolute tolerance 1e-6), otherwise stop.

## 3. Definitions
- Per case: Ti, set rate, pause and PEEP = median over the window of the 1-s grid (as for the frozen numerics).
- **Te = 60 / set rate - Ti** (s). **I:E = Ti / Te**. Printed as 1:x with x = median over cases of Te / Ti.
  Te <= 0 or a missing track = missing.
- **Fixed-window slope S_fw:** time 0 is the first sample above half the window's 95th CO2 centile (the frozen half-height crossing,
  index a). Breaths = the frozen valid breaths (run 0.8-6 s, plateau mean >= 15 mmHg) whose run lasts >= 1.5 s. s_b = slope of a
  straight-line fit to samples a + int(0.5 x 62.5) up to, not including, a + int(1.5 x 62.5). P_b = the frozen plateau mean (middle 50% of
  the run), unchanged. S_fw = median over breaths of s_b / P_b. The usable set is not changed; the number of cases with < 150 such breaths
  is reported; a case with none is missing.
- **Missing data:** the frozen handling (reference equations: complete cases; score AUROC: missing dropped; logistic models: fold-median
  imputation). If > 10% of the 3,682 cases miss Te, I:E or PEEP, stop and report.

## 4. Analyses
All with the frozen functions: auc_ci from analyse_exact.py (sha256 4ffacc28...951a); fit_eq, zf, oof, boots, dauc and auc_ci
from analyse_full.py (sha256 5ad710dc...1f79). 2,000 stratified resamples, default_rng(2027), percentile 95% CI, three decimals.
**Gates:** before every new call the same function must return 0.796 [0.748, 0.843], 120/3,562, for raw S_IIIn on the full cohort; before the
logistic models oof must return 0.790, 0.879 and +0.088 [0.059, 0.121]. Any miss = stop.

**A. Timing and PEEP**
- A1 Table I and \slotTimingDesc: median [IQR] of Ti, set rate, Te, Te/Ti, pause and PEEP by grade; % with PEEP >= 3 mbar; univariate AUROC
  of Te, I:E and PEEP (report only). The slot states the direction and the medians in moderate+ (120 cases pooled) vs Normal. If two
  medians are equal at the printed precision, the text says so and does not claim a difference.
- A2 \slotIEz: reference equations for S_IIIn, upstroke and alpha refitted with Te, I:E and PEEP added to the six frozen covariates;
  same winsorising, same KFold(5, shuffle, 2027) on Normal, all-Normal equation for the rest. AUROC of the refitted z_SIIIn.
- A3 \slotIEd, \slotAbsIE, Table II row: base model = demographics + rate, TV/kg, ETCO2, Te, I:E, PEEP; full model = base + the four capnogram
  terms (refitted z of S_IIIn, upstroke, alpha; compliance/kg). Delta = full - base, paired. **This is the "adjusted delta" of the rule.**
  Report only: the same delta in complete cases.
- A4 \slotFW: AUROC of raw S_fw. **This is the "fixed-window raw AUROC" of the rule.**

**F. Label-informed baseline**
- F1 \slotNoASA: demographics without ASA and department (age, sex, BMI); its AUROC, and delta after adding the four frozen capnogram terms.
- F2 \slotDemRule: out-of-fold risk of the full demographic model (age, sex, BMI, ASA, department). Threshold = the 181st highest risk among
  the 3,562 Normal (181 = the number the centile rule flags, 5.1%); flag = risk >= threshold. Sensitivity with bootstrap CI (flags fixed, as for
  the centile rule) and two-group PPV.

**G. Age >= 40 y** \slotForty: raw S_IIIn AUROC, moderate+ vs Normal aged >= 40 y at surgery, with the number of positives.

**H. Bootstrap** \slotBoot = ", of fixed out-of-fold predictions" (the frozen script does not refit). Robustness clause: the full-cohort
delta with both logistic models refitted in each of the same 2,000 resamples. Every copy of a patient keeps that patient's original fold, so
no patient is in both training and test data; imputation, winsorising and scaling are redone in each training set; z-scores are kept fixed.
Percentile CI; the point estimate stays +0.088.

## 5. Reporting rule (copied word for word from W9_AUDIT_REVISION.md section 2)

**Reporting rule (fix in the plan before any run):**
1. Adjusted Δ CI excludes 0 **and** point ≥ +0.050 → verdict: *"Adjusting for breath timing and PEEP left more than half of the increment."* Conclusion slot: *", and adds to demographics after adjustment for breath timing and PEEP"*.
2. Adjusted Δ CI excludes 0, point < +0.050 → verdict: *"Adjusting for breath timing and PEEP reduced the increment, so part of it reflects how patients were ventilated."* Conclusion slot: *", and adds modestly to demographics after adjustment for breath timing and PEEP"*.
3. Adjusted Δ CI includes 0, **or** the fixed-window raw AUROC is below 0.70 → **stop.** Open a Fable chat to reframe the paper as a reference-values and physiology paper (title, abstract, contributions, Discussion). Do not fill the slots.

Report every number whatever it is. Add each one to `number_sources.md`.

Reading of the rule, fixed now: values are compared as reported by the frozen functions (three decimals). "Excludes 0" = lower limit > 0.
