# Pilot plan and pass criteria: section 7d of the authors' project file, as it stood before the pilot

*Note added on 2026-12-25; it is not part of the original text.* Everything below the line is section 7d of the authors' project file, copied without change from the conversation with Claude in which it was written. That conversation was last active on 2026-11-30 at 08:04:19 UTC. The pilot's feature code and `PRE_RUN_NOTES.md` were hashed at 08:18:09 UTC, and `PRE_RUN_NOTES.md` refers to this section as "7d".

This section was **dated, not hashed**. Its date rests on the conversation's timestamp, which the authors can show but which is in no released file. The sha256 of this file in `SHA256SUMS.txt` was taken on 2026-12-25 and fixes its content from that day only. The same four pass criteria are in `scripts/analyse_F.py` (lines 74-77), whose hash was first recorded after the pilot, and in `REVISION_R1.md`, hashed before the control re-sample.

The text says "pre-registered": the plan was written down and self-locked, not registered. "Normal" is the group now called NDA, and "re-test" is the control re-sample. Two data-handling amendments followed (`AMENDMENTS.md`). The pilot kept 120 usable moderate-or-worse cases, not the 170 expected here.

---

### 7d. F kill-pilot (pre-registered 2026-11-30; do not change thresholds after seeing results)
- **Pool:** GA cases with Primus/CO2, preop_pft ∈ {Normal, Mild/Moderate/Mixed-or-pure/Severe obstructive}, opstart − anestart ≥ 20 min, excluding all dev IDs in 7c.
- **Window and exclusions (frozen):** anestart+15 min → min(opstart, anestart+60 min). Need ≥150 valid breaths; drop a breath if its duration is outside 0.8–6 s or its plateau mean is <15 mmHg. Exclude the case if median PIP changes >30% between the window's first and last 5 min (one-lung ventilation or position change). Report the exclusion count by group.
- **Test sample:** ALL remaining Moderate + Mixed/pure + Severe obstructive cases (primary positives, expect ~170 usable) + 500 Normal sampled with `numpy.random.default_rng(2027)` + 200 Mild obstructive (same rng, secondary).
- **Primary feature (no training):** SIIIn exactly as in pft_k10.py (code hash recorded before the run).
- **Model:** logistic regression (5-fold stratified CV, seed 2027) with capnogram features [SIIIn, phase-II upstroke time (10→90% of plateau), alpha angle proxy (phase-II slope ÷ phase-III slope), ETCO2, plateau duration] + ventilator [RR, TV/kg PBW, compliance/kg PBW].
- **Baseline:** demographics logistic regression [age, sex, BMI, ASA, department]; also age alone.
- **Metrics:** AUROC with 2,000-sample bootstrap 95% CI (seed 2027); ΔAUROC (demographics + capnogram − demographics) with paired bootstrap CI; Spearman ρ of SIIIn vs severity ordinal (Normal 0, Mild 1, Moderate 2, Mixed/Severe 3); subgroup AUROC within thoracic and non-thoracic departments.
- **PASS (all four):** (1) SIIIn AUROC (moderate+ vs normal) ≥0.75 with CI lower bound ≥0.70; (2) ΔAUROC ≥ +0.08 with CI excluding 0; (3) median SIIIn rises monotonically Normal < Mild < Moderate+ and ρ ≥0.20; (4) SIIIn AUROC ≥0.70 in the non-thoracic subset.
- **KILL (any one):** SIIIn AUROC <0.70; ΔAUROC < +0.04; non-thoracic AUROC <0.65; no dose-response (ρ <0.10).
- **In between:** one feature revision is allowed (state it in writing first), then re-test on 500 *fresh* Normal cases (`default_rng(2028)`) and the same positives. A second miss = KILL.
- **Outputs:** pilot_F_results.json, fig_F_capnograms.png (median normalised breath per group), fig_F_roc_dose.png, pilot_F_code.zip.
