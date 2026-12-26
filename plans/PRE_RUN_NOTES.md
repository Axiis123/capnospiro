# F kill-pilot: implementation choices fixed before any test case is loaded (2026-11-30, Chat 4)

These choices fill in details that 7d leaves open. None of them changes a 7d threshold, window, rule or seed.

1. **Pool:** cases.ane_type == 'General'; Primus/CO2 present in /trks; preop_pft in {Normal, Mild obstructive, Moderate obstructive, Mixed or pure obstructive, Severe obstructive}; opstart - anestart >= 1200 s. Excluded dev IDs: dev_ids_pft_seed31.json (80) and dev_ids_seed7.json (40), plus the sevo seed-11 (20) and NIBP seed-13 (30) dev picks. Those two sets have no json file, so they are regenerated with the exact code from sevo_k10.py and nibp_porh_k10.py.
2. **Sampling:** rng = numpy.random.default_rng(2027). Normal = rng.choice(sorted normal ids, 500, replace=False), then Mild = rng.choice(sorted mild ids, 200, replace=False) from the same rng. All moderate+ are included. Sampling is done on the pool *before* extraction, so post-extraction exclusions reduce the n.
3. **Breath "plateau mean"** = mean of the middle-50% segment, the same quantity as the SIIIn denominator.
4. **Case exclusions, in order:** load failure or no CO2 data -> <150 valid breaths -> PIP missing in the first or last 5 min -> |PIP_last5 - PIP_first5| / PIP_first5 > 0.30.
5. **PBW** = 50 (male) / 45.5 (female) + 0.91 x (height_cm - 152.4). TV/kg = TV / PBW; C/kg = COMPLIANCE / PBW.
6. **Models:** sklearn LogisticRegression(max_iter=5000, C=1.0). Inside each training fold: median imputation, winsorising at the fold's 1st/99th percentiles (continuous features only; protects against the ratio feature `alpha` blowing up), and StandardScaler. Department one-hot (General surgery is the reference); sex is binary; ASA is numeric. Primary training and evaluation are moderate+ (Moderate, Mixed-or-pure, Severe) vs Normal. Mild is excluded from model fitting and used only in the dose-response and in a secondary SIIIn mild-vs-normal AUROC. CV = StratifiedKFold(5, shuffle=True, random_state=2027); AUROC is computed on pooled out-of-fold predictions.
7. **Models reported:** age only; demographics [age, sex, BMI, ASA, department]; capno+vent [SIIIn, upstroke, alpha, ETCO2, plat_dur, RR, TV/kg, C/kg]; combined = demographics + capno+vent. ΔAUROC = combined - demographics.
8. **Bootstrap:** 2,000 resamples, rng default_rng(2027), stratified by class (positives and negatives resampled separately). The paired ΔAUROC uses the same indices for both models. CI = percentile 2.5/97.5.
9. **Dose-response:** ordinal Normal 0, Mild 1, Moderate 2, Mixed-or-pure/Severe 3. Spearman rho of SIIIn vs ordinal over all usable sampled cases. Monotonicity is checked on group medians Normal < Mild < Moderate+.
10. **Subgroups:** department == 'Thoracic surgery' vs all others; SIIIn AUROC moderate+ vs normal within each.
11. **Direction:** SIIIn AUROC is computed with higher SIIIn = obstructive (as in K10). The sign is not flipped after seeing the data.
