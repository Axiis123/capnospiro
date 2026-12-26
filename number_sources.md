# Where each number in the paper comes from

The numbers in the paper, with their value in the released files and the file that holds them. All paths are in this repository.

**Vocabulary.** "NDA" is the group with no documented abnormality: the VitalDB `preop_pft` value "Normal", which was also given to patients with no pulmonary function test on record. Field names inside the files (`Normal`, `spec`, `reference_equations`) are code names and were kept. The share of NDA not flagged is not a specificity, and PPV and NPV are two-group, apparent values.

**Tags.** A tag such as **[W7, 10]** gives the draft revision (and edit) that brought a row in or changed its wording. Rows ~~struck through~~ are numbers that left the paper; they are kept for the audit trail.

| Code | Released file |
|---|---|
| PIL | Pilot: `results/pilot_F_results_v11.json` |
| RES | Control re-sample: `results/retest_results_R1.json`; unrevised block: `results/retest_results_v11.json` |
| A3 | Full cohort, adults: `results/full_cohort_results_A3.json`, `data/full_cohort_features_A3.csv`; rules and exclusions: `plans/AMENDMENT_A3_PROPOSED.md` |
| S1 | Logistic-model rows of the same JSON (`main.models`, `robustness`, `logistic_model_rows`), from the frozen `scripts/analyse_full.py` run with the age filter |
| OP | Operating points: `results/operating_point_results_A3.json` |
| V10 | Full cohort before amendment A3: `results/full_cohort_results.json` |
| PH | Post hoc timing, PEEP and demographic checks: `analysis/posthoc_W9/posthoc_w9_results.json` (sha256 5131160d…41fa), under `POSTHOC_W9.md` (sha256 a9c6893c…bcb8, hashed 2026-12-22 09:24 UTC before extraction) |
| PH10 | Post hoc increment by term: `analysis/posthoc_W10/posthoc_w10_results.json` |
| SUP | Post hoc supine check: `analysis/supine_check_results.json` |
| SMP | Sample files `data/test_sample.csv` and `data/retest_sample.csv`, joined to the per-case features |
| FIG, PB | `results/figures_W4_log.json`; Fig. 1 panel B, read by eye |
| T1csv | `results/tables/Table1_cohort.csv` |
| LBL, DB | `preop_pft` strings in the feature files; the VitalDB cases table and its documentation |
| RULE | Case rules: `plans/PRE_RUN_NOTES.md`, `scripts/features_F_v11.py`; the pilot's four criteria: `plans/PILOT_CRITERIA_30Nov.md` (dated, not hashed) and `scripts/analyse_F.py`, lines 74-77 |
| Ref, RefA | The cited paper; its abstract |
| Arith. | Arithmetic on the listed sources |

## Abstract

| Number in text | Value at source | Source |
|---|---|---|
| ~~n = 120 moderate+~~ | 120 | PIL, RES, A3 (reworded) |
| **[W7, 11b]** 120 patients (moderate-or-worse) | 120 | PIL, RES, A3 |
| **[W8, 1]** subject of the sentence is now "the slope" (raw S_IIIn): 120 patients, AUROC 0.79 / 0.796 unchanged | wording only; same numbers as the rows above | PIL, RES, A3 |
| AUROC 0.79 pilot / control re-sample | 0.792 / 0.786 | PIL / RES |
| 0.796 (0.748–0.843), 3,562 | 0.796 [0.748, 0.843], 3,562 | A3 |
| ~~restrictive AUROC 0.45 (0.42–0.50)~~ | z 0.454 [0.415, 0.496] | A3 (removed W5) |
| **[W5, 2]** restrictive AUROC 0.46 (0.42–0.51) | raw S_IIIn restrictive vs NDA 0.461 [0.422, 0.505] | A3; Table II C |
| +0.085 (0.049–0.120) | +0.085 [0.049, 0.120] | RES |
| 33% of moderate+ flagged | sens 0.325 | A3 / OP |
| 5.1% NDA, 5.8% restrictive | 5.1, 5.8 | A3 / OP |
| ~~share of NDA not flagged 0.95, NPV 0.98~~ | 0.949, 0.977 | A3 / OP (removed from abstract W5) |
| **[W9]** 0.088 (0.059–0.121) added to demographics | Δ +0.088 [0.059, 0.121] | S1; PH `gate_models` |
| **[W9]** 0.083 (0.052–0.115) with breath timing and PEEP adjusted (`\slotAbsIE`) | `A3_adjusted.delta` | **PH** |
| **[W9]** "z-scores…, with compliance" | wording: compliance/kg enters the model raw, not as a z-score (CAP_R1) | `analyse_full.py` |
| **[W5, 3]** 15% of those flagged had moderate+ | 39/267 = 14.6% | OP counts, A3 (Arith.) |
| **[W5, 3]** 2.8% overall | 120/4,242 = 2.83% | A3 (Arith.) |
| **[W5, 1]** 3,562 NDA adults | 3,562 | A3 |

## Introduction

| Number in text | Value at source | Source |
|---|---|---|
| **[W7, 18]** about four in five cases undiagnosed in population surveys | 81.4% of spirometrically defined COPD undiagnosed (30,874 participants) | RefA [lamprecht2015], ref [2] |
| 144 cardiac-surgery patients | Babik 2012 | Ref [babik2012] |
| ~~33 volunteers~~ | Tusman 2013 | Ref [tusman2013] (left the paper W9) |
| 3,562 adults | 3,562 | A3 |

## Methods

| Number in text | Value at source | Source |
|---|---|---|
| 6,388 cases | cases table | DB |
| 62.5 Hz; ≥20 min to incision | | DB, RULE |
| 161 development cases excluded | 161 | DB |
| **[W5, 7]** label strings ``Moderate obstructive'', ``Mixed or pure obstructive'', ``Severe obstructive'' | exact `preop_pft` values | LBL; DB |
| **[W5, 7]** eight borderline records not used | Borderline 8 (cases table) | DB |
| **[W5, 9a]** equations fitted in 750 further NDA controls | 750 | RES |
| 39 usable <18 y, 10 infants | 39, 10 | A3 (A3 amendment) |
| ≥18 y | A3 rule | A3 |
| window +15 min, ≤45 min | anestart+15 → min(opstart, anestart+60) | RULE, `features.py` |
| breath threshold ½ × 95th centile; 0.8–6 s; middle 50%; ≥15 mmHg | | `features.py` (v1.1) |
| ≥150 breaths; PIP change >30% | | RULE |
| upstroke 10–90% | | `features.py` |
| n = 3,560 (equations) / 3,562 (centiles) | 3,560 / 3,562 | A3 |
| (age−60)², winsorised 1st/99th | | `analyse_full.py` fit_eq |
| 1.4826·MAD; 5-fold cross-fitted | | RES (R1), `analyse_full.py` |
| 5th/50th/95th centiles | | A3, `reference_v1_1.json` |
| 397 NDA; criteria ≥0.75 / ≥0.70 / ≥0.08 / ρ ≥0.20 / ≥0.70 | | RULE, PIL |
| 374 fresh NDA | 374 | RES |
| 2,000 bootstrap resamples; **[W9]** out-of-fold predictions fixed (`\slotBoot`) | not refitted (`dauc`, plan section 9) | RULE, `analyse_full.py` |
| **[W9]** fixed window 0.5–1.5 s; age ≥40 y | plan sections 3–4 | POSTHOC_W9.md |
| SHA-256 | | README, "Plans, amendments and timestamps" |
| **[W7, 7]** three amendments: two data-handling fixes in the pilot; adults only | A1 window clip, A2 PIP start (v1.1); A3 adults only (sha256 6821c7b3…8b5c) | `plans/AMENDMENTS.md`; `plans/AMENDMENT_A3_PROPOSED.md` |
| z ≥ 1.645; 95th centile | | `plans/FULL_COHORT_PLAN.md` sections 7 and 4.3 |
| **[W7, 10]** same 5% target (centile rule) | z ≥ 1.645 is the one-sided 95th point; the 95th centile flags 5% of NDA by construction | definition; A3 (no new number) |
| capnospiro v1.1; 29 tests | 29 passed | `pytest` |
| ~~50 cases to 2×10⁻¹²; 5,835 of 5,836~~ | max 1.8e-12; 5,835/5,836 | `reproduction_report_whole_file.json` (left the paper; in the README) |

## Results

| Number in text | Value at source | Source |
|---|---|---|
| 5,625 eligible; 4,242 usable | | A3 |
| about 25% excluded per group | NDA 24.6%, Mild 23.6%, Mod+ 25.0%, Restr. 25.6% | A3 `exclusions_by_group` (Arith.) |
| rate 13–14 min⁻¹ in every group | medians 13/13/14/13/13 | T1csv (from A3 features) |
| **[W5, 12a]** tidal volume 6.2–6.3 vs 7.1 mL/kg PBW | medians Moderate 6.249, Mixed/severe 6.294, NDA 7.098 | T1csv; Table I |
| pilot 3 of 4; +0.078 vs +0.08 | | PIL |
| control re-sample 0.786 [0.733, 0.837]; +0.085 [0.049, 0.120]; non-thoracic 0.799 | | RES |
| **[W7, 15]** control re-sample ρ 0.42 | Spearman ρ 0.417 | RES |
| unrevised block +0.089 | | RES |
| 0.796 [0.748, 0.843]; z 0.765 [0.711, 0.818] | | A3 |
| `\slotD`: demographics 0.790, combined 0.879, Δ +0.088 [0.059, 0.121] | | **S1** |
| medians 4.0 / 5.9 / 7.5 / 9.5 ×10⁻² s⁻¹ | 4.0 / 5.91 / 7.49 / 9.47 | A3, FIG |
| mild 0.700 [0.671, 0.727] | | A3 |
| **[W5, 14]** up to 0.05 of plateau height below NDA in the first second | max abs diff Moderate 0.0497, Mixed/severe 0.0469; extreme is negative at ≈0.25–0.35 s (pre-onset positive peaks ≈+0.045 / +0.038) | FIG; PB |
| **[W5, 14]** restrictive within 0.01 of NDA | 0.0077 | FIG |
| restrictive z 0.454 [0.415, 0.496]; mod+ vs restr. 0.810 [0.757, 0.858] | | A3 |
| **[W7, 8]** restrictive vs NDA, raw S_IIIn 0.461 [0.422, 0.505] (Results D) | 0.461 [0.422, 0.505] | A3; Table II C |
| **[W9]** without ASA and department: demographics 0.764; increment +0.108 [0.075, 0.146] (`\slotNoASA`) | `F1_no_ASA_department`: 0.764 [0.718, 0.804]; combined 0.872 | **PH** |
| **[W9]** median I:E 1:1.9 in both groups (`\slotTimingDesc`) | median Te/Ti 1.885 vs 1.885 | **PH** `A1_by_grade` |
| **[W9]** PEEP ≥3 mbar in 48% vs 52% | 57/120 = 47.5%; 1,854/3,556 = 52.1% | **PH** `pct_PEEP_ge3` |
| **[W9]** z_SIIIn with timing and PEEP 0.764 [0.711, 0.819] (`\slotIEz`) | `A2_z_SIIIn_timing_PEEP`, 119/3,539 | **PH** |
| **[W9]** increment with timing and PEEP +0.083 [0.052, 0.115] (`\slotIEd`; also Discussion) | `A3_adjusted`: 0.791 → 0.874 | **PH** |
| **[W9]** fixed-window S_IIIn 0.818 [0.772, 0.864] (`\slotFW`) | `A4_fixed_window_raw`, 120/3,562 | **PH** |
| **[W9]** demographic rule: sensitivity 0.192 [0.125, 0.267], PPV 0.11 (`\slotDemRule`) | 23/120; 23/(23 + 181) = 0.113; 181/3,562 = 5.1% of NDA | **PH** `F2_demographic_rule` |
| **[W9]** age ≥40 y: 0.787 [0.735, 0.835], all 120 positives (`\slotForty`) | `G_age_ge40_raw`, 120/3,127 | **PH** |
| **[W9]** increment interval with both models refitted [0.058, 0.131] | `H_refit_bootstrap` | **PH** |
| z rule: 11.0%; sens 0.51 [0.42, 0.59]; share of NDA not flagged 0.890; restrictive 9.8% | | A3 / OP |
| centile: 5.1%; cross-fitted 5.2%; sens 0.325 [0.242, 0.408]; share of NDA not flagged 0.949; apparent two-group PPV 0.18 and NPV 0.977; 3.3% prevalence | 5.25%; 0.177; pool prev 3.28% | A3 / OP |
| **[W5, 16]** flagging no one gives NPV 0.967 | 3,562/3,682 = 0.9674 | A3 (Arith.) |
| **[W7, 9]** 3.3% prevalence labelled "(moderate+ and NDA only)" | 120/3,682 = 3.28% (two-group); whole cohort 120/4,242 = 2.83% | A3 (Arith.) |
| restrictive flagged 5.8% [2.7, 8.9] | | A3 / OP |
| all 39 centile-flagged also z-flagged | | A3 |
| men 0.749; women 0.864 (19); non-thoracic 0.809; thoracic 0.753 (23) | | A3 |
| **[W5, 17]** thoracic 0.753 [0.630, 0.860] | robustness.6.2_thoracic.SIIIn | S1; A3 |
| **[W5, 17]** thoracic: only increment whose interval includes zero; includes the full-cohort value | every other capnogram Δ in `robustness` / `logistic_model_rows` has lo > 0; +0.088 ∈ [−0.031, 0.109] | S1 |
| thoracic increment +0.036 [−0.031, 0.109] | | **S1** |
| typical settings 0.837 [0.761, 0.904], 40 positives | | A3 |
| `\slotDtyp`: +0.049 [0.019, 0.081] (demographics 0.816, combined 0.865) | | **S1** |
| `\slotDset`: +0.082 [0.051, 0.115] | | **S1** |
| quality rules ≤0.014 | 0.803, 0.782 vs 0.796 | A3 (Arith.) |
| **[W8, 6]** post hoc supine check: 69 positives, S_IIIn 0.811 [0.748, 0.869] | `supine_raw_SIIIn`: auc 0.811, lo 0.748, hi 0.869, n_pos 69, n_neg 2,057; gate `gate_full_A3_raw` = 0.796 [0.748, 0.843], 120/3,562 | **SUP** |
| paediatric-inclusive: 0.796 [0.746, 0.842], z 0.755, restrictive 0.445, Δ +0.080 [0.052, 0.110] | | V10; A3 `v10_sensitivity` |

## Discussion / Conclusion

| Number in text | Value at source | Source |
|---|---|---|
| AUROC 0.79; 0.796; +0.085 | | PIL, RES, A3 |
| **[W5, 19]** stable across control samples: +0.078, +0.085, +0.088; same 120 cases | | PIL, RES, **S1** |
| **[W5, 19]** demographics alone 0.790; combined 0.879 | | **S1** |
| 144 vs 3,682 non-cardiac patients | 120 + 3,562 | Ref; A3 (Arith.) |
| equations explain 20% of variance | R² 0.200 | A3 |
| **[W7, 17]** awake capnometry with a dedicated device: AUROC 0.89 | best diagnostic model AUROC 0.890 (sensitivity 0.771, specificity 0.850 in that study; 294 COPD) | RefA [talker2024], ref [12] |
| sensitivity 0.33 with a share of NDA not flagged of 0.95 | 0.325 / 0.949 | OP (reworded in W12) |
| ~~6 in 100 adults (267 of 4,242)~~ | 181 NDA + 73 obstructive (39 mod+ + 34 mild) + 13 restrictive | OP counts (fp 181, any-obstruction tp 73), A3 (13 of 224) (Arith.) (removed W5) |
| ~~about 1 in 6 flagged has mod+~~ | PPV 0.177 (39/220) | A3 / OP (removed W5) |
| ~~1 in 30 overall (3.3%)~~ | 3.28% | A3 (removed W5) |
| ~~5-fold enrichment~~ | 0.177 / 0.0328 = 5.4 | Arith. (removed W5) |
| ~~29% of flagged have some obstruction~~ | PPV any 0.287 | A3 / OP (removed W5) |
| **[W5, 20]** 267 of 4,242 adults (6.3%) | 181 NDA + 34 mild + 39 mod+ + 13 restrictive = 267; 267/4,242 = 6.29% | OP counts, A3 (Arith.) |
| **[W5, 20]** 39 (15%) flagged had moderate+ | 39/267 = 14.6% | OP counts (Arith.) |
| **[W5, 20]** against 2.8% of the cohort | 120/4,242 = 2.83% | A3 (Arith.) |
| **[W5, 20]** 5-fold enrichment | 14.6 / 2.83 = 5.2 | Arith. |
| **[W5, 20]** 73 (27%) obstruction of some grade, against 11% | 73/267 = 27.3%; (336 + 120)/4,242 = 10.7% | OP counts, A3 (Arith.) |
| 81 of 120 missed | 120 − 39 | A3 (Arith.) |
| 6,388 cases, no missing value | | DB |
| `\slotLeak`: 0.793 vs 0.790; Δ +0.003 [−0.007, 0.014] | | **S1** |
| **[W5, 24]** +0.049 typical settings vs +0.088 overall; thoracic 23 cases | | **S1** |
| ~~at most 13 of 1,521 (0.9%) under 18~~ | wrong: counted only the cached re-sample cases, which hold none of the 397 pilot controls | corrected W9 |
| **[W9]** 19 of 1,521 (1.2%) under 18 | pilot 6 of 397, control re-sample 4 of 374, controls used for the equations 9 of 750 | **SMP** |
| **[W9]** "left more than half of the increment" (`\slotIEverdict`) | 0.083 vs 0.088; rule branch 1 (CI excludes 0, point ≥ 0.050) | **PH** `rule_branch` |
| share of NDA not flagged 0.95 (Conclusion; reworded in W12) | 0.949 | OP |
| **[W5, 26]** 0.33 sensitivity (Conclusion) | 0.325 | A3 / OP |

## Floats

| Number in text | Value at source | Source |
|---|---|---|
| Table I (all cells) | read from `full_cohort_features_A3.csv` + `full_cohort_results_A3.json` by `make_tables_W4.py` | A3 |
| Table II A (pilot, control re-sample rows) | transcribed in the script from PIL and RES | PIL, RES |
| Table II B raw/z columns | `full_cohort_results_A3.json` | A3 |
| Table II B Demogr./Combined/Δ | `full_cohort_results_A3.json` (`robustness`, `6.4_leakage`) | **S1** |
| **[W5, 18]** Table II B thoracic row: 23/627, 0.753 [0.630, 0.860], 0.747, 0.708, 0.745, +0.036 [−0.031, 0.109] | `robustness.6.2_thoracic` (read by `make_tables_W4.py`, in_tex now True) | **S1** |
| **[W9]** Table I PEEP medians 4 / 0 / 0 / 4 / 4; footnote "PEEP IQR 0–5 mbar in every group" | `A1_by_grade.*.PEEP` | **PH** |
| **[W9]** Table II B row "Timing and PEEP in both models": 0.764, 0.791, 0.874, +0.083 [0.052, 0.115] | `A2`, `A3_adjusted` | **PH** |
| Table II C, D; footnotes b, d | `full_cohort_results_A3.json`, `operating_point_results_A3.json` | A3 |
| **[W7, 2]** Table II C title "Grade and specificity control (full cohort)"; note "scores, no model fitted to the outcome" | wording only; no number changed | – |
| Fig. 1 n per group; Fig. 2 n, flagged 29/101 and 10/19, 3 values > 25 | | FIG; A3 (29/101, 10/19) |

## W10 (2026-12-23)
No result changed. Numbers that are new in the text or moved:

| Number in text | Value at source | Source |
|---|---|---|
| **[W10, 12]** timing or PEEP missing in 0.6% | 23 of 3,682 = 0.62% | **PH** `missing.pct_any` |
| **[W10, 7]** six post hoc checks | timing/PEEP (A2-A3), fixed window (A4), no ASA/department (F1), demographic rule (F2), age >=40 (G), refitted bootstrap (H) | POSTHOC_W9.md section 4 |
| **[W10, 22]** +0.083 with timing and PEEP (Limitation 5; interval now only in Results D, abstract, Table IIB) | `A3_adjusted.delta` 0.083 | **PH** |
| **[W10, 23]** 1,521 NDA controls in Stages 1-2 | 397 + 750 + 374 | PIL, RES (Arith.) |
| **[W10, 21]** sidestream keeps the time-based phase-III slope, underestimates phase II | sidestream/mainstream ratio 1.05 (R2 0.92); phase II 0.48 | Ref [balogh2016], postprint read 2026-12-23 |
| **[W10, 4]** >=15 mmHg "as stored in VitalDB" | threshold on the stored waveform; gain 0.075 vs 0.1 | arXiv 2610.29001 Table 2; README caveat 5 |

All other W10 edits are wording only.

## W11 (2026-12-24)
**PH10** = `analysis/posthoc_W10/posthoc_w10_results.json`, made by `posthoc_w10.py` under `POSTHOC_W10.md` (sha256 7cc55880…ab76, hashed 2026-12-23 06:50 UTC, approved by both authors 2026-12-24 08:13 UTC, before the run).

| Number in text | Value at source | Source |
|---|---|---|
| **[W11, 1]** the slope's z alone +0.074 [0.042, 0.108] (Limitation 5) | `S1.delta` 0.074 [0.042, 0.108] | **PH10** |
| **[W11, 1]** the three features +0.074 [0.041, 0.109] | `S2.delta` 0.074 [0.041, 0.109] | **PH10** |
| **[W11, 1]** compliance +0.038 [0.013, 0.062] | `S3.delta` 0.038 [0.013, 0.062] | **PH10** |
| report only, not in the paper: model AUROCs | S1 0.864 [0.827, 0.898]; S2 0.864 [0.827, 0.898]; S3 0.828 [0.791, 0.865] | **PH10** |
| **[W11, R4]** a later study of 101, r = 0.63 (Introduction) | time-based phase-III slope vs airway resistance before bypass, r = 0.63, n = 101 | Ref [csorba2016], abstract; thesis summary for "time-based" |
| **[W11, R6]** 75 s of breathing into the device | normal tidal breathing for 75 s through a mouthpiece | Ref [talker2023], full text |
| **[W11, R7]** the source hospital screened in 2013 | Seoul National University Hospital, April to August 2013 | Ref [choi2015], full text |
| ~~thoracic 23 cases in Limitation 5~~ | cut for space; still in Results F and Table II B | – |

Tables I and II re-made from the real inputs on 2026-12-24: byte-identical.
All other W11 edits are wording only.

## W12 (2026-12-24)
No result changed. Numbers that moved or left the text:

| Number in text | Value at source | Source |
|---|---|---|
| **[W12, 4]** 3,562 adults with no documented abnormality | 3,562 usable adults with `preop_pft` "Normal" | A3 |
| **[W12, 31]** share of NDA not flagged 0.949; 0.890 for the plan's rule | `spec` 0.949; 0.890 | OP |
| **[W12, 31]** ~~NPV 0.977 at 3.3% prevalence, 0.967 with no flag~~ | 0.977; 3,562/3,682 = 0.967 | left Results E; now only in Table II D and its note e |
| **[W12, 33]** sensitivity 0.33 when 5.1% of NDA are flagged | 0.325; 181/3,562 = 5.1% | OP |
| **[W12, 38]** Conclusion: 33% of that obstruction, 5.1% of NDA adults | 0.325; 5.1% | OP |
| **[W12, 36]** what "Normal" covers; who graded the abnormal results; 17 Dec. 2026 | reply from H.-C. Lee, VitalDB team | personal communication, 17 Dec. 2026 |
| ~~+0.083 in Limitation 5~~ | 0.083 | cut for space (edit 40); still in the abstract, Results D and Table II B |

## W13 (2026-12-24)
Tables I and II and Figs. 1 and 2 re-made with the W12 labels from the real inputs. Every number is unchanged. New in print: Table II note e, no-flag NPV 0.967 = 3,562/3,682 (computed in `make_tables_W4.py` from **OP** counts). `Table2_discrimination.csv`: column `spec` is now `nda_not_flagged`, `pct_flagged_normal` is now `pct_flagged_nda`.

## W14 (2026-12-25)
Wording only; no number changed. Methods D: the stages were "each fixed in writing"; the pilot's four pass criteria are "dated but not hashed" (`plans/PILOT_CRITERIA_30Nov.md`). Abstract, Table II A heading and note a: "self-locked" in place of "hash-locked"; Table II re-made by `make_tables_W4.py` from the real inputs, and only those two lines differ. Author line: corresponding e-mail. Acknowledgment: Claude Opus 5.5 and 5.6.
