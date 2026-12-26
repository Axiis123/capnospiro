# F re-test: the one allowed feature revision (R1), frozen 2026-11-30 (Chat 5) before any re-test case is loaded

## R1. Capnogram reference equations ("% predicted", as in spirometry)

**Change.** In the model block of 7d, the capnogram + ventilator features [SIIIn, upstroke, alpha, ETCO2, plat_dur, RR, TV/kg, C/kg] are replaced by:

    CAP_R1 = [z_SIIIn, z_upstroke, z_alpha, C/kg]

where z_f = (f - f_pred) / SD_ref for f in {SIIIn, upstroke, alpha}, and f_pred comes from a reference equation fitted **only on independent Normal-spirometry cases** that appear in no test set:

    f ~ 1 + age + (age - 60)^2 + male + height_cm + RR + TV/kg PBW        (OLS)

- The reference values of f are winsorised at their own 1st/99th percentiles before fitting. Test values are **not** clipped. The fold-internal 1/99 winsorising in analyse_F still applies.
- SD_ref = 1.4826 x MAD of the reference residuals.
- RR and TV/kg are measured exactly as in features_F_v11.py; PBW is as in PRE_RUN_NOTES item 5. If a covariate is missing, z = NaN, and the model's fold-internal median imputation handles it.
- ETCO2, plat_dur, RR and TV/kg are no longer **predictors**. RR and TV/kg enter only as the conditions of the reference equation.

The demographics model, the combined = demographics + CAP_R1 model, the LR settings, CV, bootstrap, seeds and every 7d threshold are unchanged. **Criteria 1, 3 and 4 use raw SIIIn, which is unchanged.**

**Physiological rationale.**
1. Spirometry never reads a raw number. FEV1/FVC is interpreted against a reference equation for age, sex and height (GLI), because lung-function indices change with age and body size in healthy people. The phase-III slope does the same: it steepens with age in normal lungs, and the time-based slope depends on lung size. A raw slope therefore mixes "old/small" with "obstructed". The capnographic equivalent of "% predicted" is the deviation from what a healthy lung of that age, sex and height gives.
2. A capnogram also depends on how it is produced. The time-based phase-III slope and phase-II shape change with tidal volume and expiratory time (Csorba/Babik 2012, the main threat in 7c). Under anaesthesia these are set by the anaesthetist, so the "test protocol" must be part of the reference, the way a spirometry manoeuvre is standardised.
3. The ventilator settings were chosen by an anaesthetist who had seen the preop spirometry (e.g. smaller TV for COPD; in 7e TV/kg alone gave AUROC 0.65 for moderate+). As direct predictors they can leak the label. As reference conditions they can only *adjust* the capnogram, not *predict* the diagnosis. ETCO2 is a ventilation target and plat_dur is set by RR and I:E, so both are dropped as predictors.
4. Compliance/kg PBW is a measured property of the patient's respiratory system, not a setting, and stays in as a predictor, as does adjustment for it (Csorba threat).
5. alpha is a ratio of phase-II and phase-III slopes. It is unstable when the phase-III slope is near 0, and the reference z-score puts it on the same scale as the others.

**What R1 is not.** It was not evaluated on the Chat-4 test data before freezing. No alternative revision was scored on test data. One alternative (an expiratory airway-pressure time constant from Primus/AWP) was examined **only on the 80 pft seed-31 dev cases** and rejected: once the valve-drop artefact is removed, the physiological tail has AUROC 0.47, so the Primus AWP does not carry the patient's expiratory decay (awp_tau*_dev.py, dev_tau.csv).

## Samples (all from the 7d pool, built exactly as in build_sample.py)
- **Fresh Normal:** remaining = 7d pool Normal minus the dev IDs (dev_ids_all.json) minus the 500 Normal in test_sample.csv. `rng = numpy.random.default_rng(2028)`; `rng.choice(sorted(remaining), 500, replace=False)`.
- **Positives:** the same 160 sampled moderate+ cases (Moderate, Mixed-or-pure, Severe) as test_sample.csv, re-extracted with the unchanged features_F_v11.py. Their features must equal Chat 4's to float precision (reproducibility check).
- **Mild for criterion 3:** the same 200 Mild sampled in Chat 4 (re-extracted). Only the normals are fresh, as 7d specifies.
- **Reference set (for R1 only):** remaining Normal minus the fresh 500. `rng = numpy.random.default_rng(2029)`; `rng.choice(sorted(...), 1000, replace=False)`. Cases with status 'ok' only.
- **Fresh Mild (secondary only):** all Mild in the pool not in test_sample.csv (~240).

## Decision (7d, unchanged)
PASS only if all four pass: (1) SIIIn AUROC >= 0.75 with CI lower bound >= 0.70; (2) Delta AUROC (demographics + CAP_R1 minus demographics) >= +0.08 with CI excluding 0; (3) monotone medians Normal < Mild < Moderate+ and rho >= 0.20; (4) non-thoracic SIIIn AUROC >= 0.70. **Anything else = KILL** (second miss).

## Secondary, reported but NOT used for the decision
- S1: the unrevised v11 model block on the fresh sample.
- S2: raw SIIIn AUROC, fresh Mild vs fresh Normal (a fully independent replication of the 7e value 0.697).
- S3: z_SIIIn alone (no case-level training on test data), moderate+ vs normal.
- S4: reference-equation coefficients and R^2.
