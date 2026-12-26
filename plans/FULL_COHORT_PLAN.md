# F full-cohort analysis plan (build step W1), locked 2026-11-30 (Chat 6) before any new case is extracted or analysed

## 0. Status of these analyses
- **The confirmatory result of the paper remains 7e + 7f** (pre-registered kill-pilot, Chat 4; pre-registered re-test with revision R1, Chat 5; PASS 4/4). Nothing in this plan can change that verdict.
- Everything below is **descriptive / secondary**. There are no pass/fail thresholds. Where an expectation is written down (restrictive control, operating point), it is written here only so that the result cannot be reinterpreted after it is seen.
- **The full cohort contains no new moderate+ positives.** The pilot pool already took every non-dev moderate+ case (160). The full cohort adds new Normal, Mild and restrictive cases only, so it narrows the control-side uncertainty and adds a specificity control; it is not an independent replication of the positives. This must be said in the paper.
- Code: `features_F_v11.py` (sha256 a6d2c685…6dc8) unchanged for features; the R1 reference-equation recipe of `analyse_F_R1.py` (sha256 6d0262b3…82d8) unchanged except that the reference set becomes all usable Normal with 5-fold cross-fitting (section 3). The analysis script `analyse_full.py` is written after this file is hashed and implements only what is listed here.

## 1. Population
- VitalDB cases (api.vitaldb.net/cases, downloaded 2026-11-30) with `ane_type == 'General'`, a `Primus/CO2` track, and `opstart − anestart ≥ 1200 s` (as 7d).
- `preop_pft ∈ {Normal, Mild obstructive, Moderate obstructive, Mixed or pure obstructive, Severe obstructive, Mild restrictive, Moderate restrictive, Severe restrictive}`. Borderline obstructive (n≈8) is excluded.
- **Dev IDs (dev_ids_all.json, 170 IDs) are excluded from the primary population**, exactly as in 7d. One sensitivity analysis (6.8) adds the dev cases back.
- Groups: Normal (ordinal 0), Mild obstructive (1), Moderate obstructive (2), Mixed-or-pure + Severe obstructive (3), Restrictive (R, all grades pooled; not on the ordinal). Moderate+ = ordinal 2–3.

## 2. Feature extraction
- Every case in section 1 is run through the unchanged `features_F_v11.py` (window anestart+15 min → min(opstart, anestart+60 min) clipped to ≥0; ≥150 valid breaths; PIP change ≤30%). Status codes and the usable rule (`status == 'ok'`) are unchanged.
- **Cache reuse:** the 2,100 cases in `retest_features_v11.csv` (Chat 5) are reused, not re-extracted. Check: 20 cached cases drawn with `default_rng(2027)` are re-extracted and must match to float precision; if any does not, everything is re-extracted.
- Exclusions are reported by group (status × group table).

## 3. Reference equations (5-fold cross-fitted on Normal)
- Recipe = R1: for f ∈ {SIIIn, upstroke, alpha}, OLS f ~ 1 + age + (age−60)² + male + height + RR + TV/kg PBW on usable Normal cases with complete covariates; reference f winsorised at its own 1st/99th centiles before fitting; SD_ref = 1.4826 × MAD of residuals; z = (f − pred)/SD_ref; test values not clipped; missing covariate → z = NaN.
- **Cross-fitting:** usable Normal cases are split by `KFold(5, shuffle=True, random_state=2027)`. Each Normal case's z uses the equation (coefficients and SD_ref) fitted on the other four folds. Every non-Normal case (Mild, Moderate+, Restrictive) uses the equation fitted on all usable Normal cases.
- Reported: the all-Normal coefficients, SD_ref, R² and n (these are the published reference equations / artefact), and the fold-to-fold range of each coefficient.

## 4. Descriptive analyses
4.1 Per group (Normal, Mild, Moderate, Mixed/Severe, Moderate+, Restrictive): n usable; median [IQR] of raw SIIIn, z_SIIIn, z_upstroke, z_alpha, C/kg; % with z_SIIIn ≥ 1.645; age, % male, % thoracic.
4.2 Dose-response: Spearman ρ of raw SIIIn and of z_SIIIn vs ordinal 0–3 (Normal + obstructive only); monotone medians (yes/no).
4.3 Centile chart data: Normal SIIIn 5th/50th/95th centiles vs age by linear quantile regression on age and (age−60)² (statsmodels QuantReg, or the equivalent sklearn QuantileRegressor with alpha=0), sexes pooled and by sex; the fraction of Moderate+ and of Mild above the Normal 95th centile line.

## 5. Discrimination, moderate+ vs Normal (full cohort)
- Univariate, no training: raw SIIIn; z_SIIIn; age.
- Models: LR exactly as analyse_F_R1.py `oof()` (StratifiedKFold(5, shuffle, 2027); fold-internal median imputation and 1/99 winsorising of non-binary columns; standardise; LogisticRegression(C=1, max_iter=5000)). DEM = [age, male, bmi, asa, dep_Thor, dep_Gyne, dep_Urol]; CAP_R1 = [z_SIIIn, z_upstroke, z_alpha, C/kg].
  - age; demographics; CAP_R1 alone; combined = DEM + CAP_R1; ΔAUROC combined − demographics.
- Also: Mild vs Normal (raw SIIIn, z_SIIIn); any obstruction (ordinal 1–3) vs Normal (raw SIIIn, z_SIIIn).

## 6. Robustness (all secondary)
For each: raw SIIIn AUROC and z_SIIIn AUROC, moderate+ vs Normal, plus ΔAUROC (combined − demographics) where stated.
6.1 Sex-stratified: men; women (Δ included; within-sex the `male` column is constant and is kept as is, harmless after standardisation with sd=0→1).
6.2 Thoracic vs non-thoracic surgery (Δ included).
6.3 Ventilator settings within the Normal IQR: cases whose RR and TV/kg PBW both lie within the 25th–75th centiles of usable Normal (Δ included).
6.4 Leakage check, with vs without ventilator settings as predictors: (a) VENT = [RR, TV/kg, ETCO2] alone; (b) DEM + VENT; (c) DEM + CAP_R1 + VENT; compared with DEM and DEM + CAP_R1. Also (d) the unrevised v11 block DEM + [SIIIn, upstroke, alpha, ETCO2, plat_dur, RR, TV/kg, C/kg] for continuity with 7e/S1.
6.5 Window length: cases with win_s ≥ 1800 s vs < 1800 s.
6.6 Breath-count rule: relax ≥150 to ≥50 valid breaths (cases with status `lt150_breaths` and nbreath ≥ 50 added back, PIP rule still applied). z for added cases from the all-Normal equation of section 3 (unchanged).
6.7 PIP rule: add back `pip_change_gt30` cases.
6.8 Dev cases added back (labelled contaminated: these were seen during feature development).

## 7. Clinical operating point (fixed, not tuned)
- Flag = z_SIIIn ≥ 1.645 (one-sided 95th centile of the Normal reference by construction).
- Moderate+ vs Normal: sensitivity, specificity, PPV, NPV at the sample prevalence. Also NPV and PPV re-weighted to the prevalence of moderate+ among (Normal + moderate+) in the eligible VitalDB pool before exclusions.
- Any obstruction (Mild+) vs Normal: sensitivity, specificity, PPV, NPV.
- Restrictive: % flagged.
- A secondary operating point uses the combined model probability at the threshold that gives 90% specificity in the training folds — **not run**; only the fixed z rule is reported, to avoid tuning.

## 8. Specificity control: restrictive spirometry
Expectation written down now: if SIIIn reflects airflow obstruction rather than "abnormal lungs" or age/sex, then (i) median z_SIIIn in Restrictive is lower than in Moderate+; (ii) z_SIIIn AUROC Restrictive vs Normal is lower than Moderate+ vs Normal, with non-overlapping 95% CIs; (iii) z_SIIIn AUROC Moderate+ vs Restrictive is > 0.5 with the CI excluding 0.5. Reported: these three, plus the % flagged (section 7). The result is reported whatever it is.

## 9. Statistics
- All CIs: 2,000-sample **stratified** bootstrap (positives and negatives resampled separately), `numpy.random.default_rng(2027)`, percentile 2.5/97.5. Each comparison builds its own bootstrap index set from a fresh `default_rng(2027)`. ΔAUROC CIs use paired bootstrap on the same index sets. Model predictions are out-of-fold and are not refitted inside the bootstrap (as in 7e/7f).
- Proportions (sens/spec/PPV/NPV): same stratified bootstrap.

## 10. Outputs
full_cohort_results.json; full_cohort_features.csv (per case: ids, group, demographics, all v11 features, z-scores, fold); full_cohort_code.zip; fig_F_capnograms.png (median normalised breath by grade incl. Restrictive); fig_F_roc_dose.png (full cohort, R1 models); fig_F_centiles.png (Normal SIIIn 5/50/95th centiles vs age with obstructive cases overlaid).
