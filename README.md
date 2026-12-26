# capnospiro

**Capnogram adjustment equations, age/sex centiles and an airflow-obstruction case-finding flag from the routine anaesthesia sidestream capnogram.**

Every intubated, ventilated patient already produces a capnogram. `capnospiro` measures the normalised phase-III slope (S<sub>IIIn</sub>) and two secondary shape features from the routine CO<sub>2</sub> waveform recorded before incision, during the first part of general anaesthesia. It expresses them against adjustment equations and age/sex centiles from **3,562 adults with no documented abnormality (NDA)** in [VitalDB](https://vitaldb.net) (equation set v1.1), and returns a flag when S<sub>IIIn</sub> lies **above the NDA 95th centile for the patient's age and sex**, meaning "consider spirometry".

**Who the NDA group is.** NDA is VitalDB's `preop_pft` value "Normal". The maintainers confirmed that this value was also given to patients with no pulmonary function test on record, and the public data cannot separate tested from untested patients. The abnormal grades are the hospital pulmonary-function laboratory's interpretation in the electronic record; VitalDB did not re-grade them (H.-C. Lee, VitalDB team, Seoul National University Hospital, personal communication, 17 Dec. 2026).

Some file, function and output names contain `reference` or `normal` (`reference.py`, `reference_v1_1.json`, `use_reference`, `above_normal_p95`). They are code names and were kept so that hashes and scripts still match: the files are fitted in the NDA group and are not reference values for healthy lungs.

> Research software, not a medical device. The flag is a case-finding prompt, not a diagnosis. It has been
> derived and evaluated at one centre (Seoul National University Hospital, via VitalDB) on one monitor
> (Dräger Primus sidestream CO<sub>2</sub>, 62.5 Hz) in adults under mechanical ventilation. Read the caveats below before using it.

## What it found (VitalDB adults, amendment A3)

The full-cohort numbers are descriptive. The pilot and the control re-sample were pre-specified and self-locked; "Plans, amendments and timestamps" below lists which files were hashed, and when. "Moderate+" means moderate-or-worse obstruction on record.

| Recorded moderate+ obstruction vs NDA (120 vs 3,562 adults) | AUROC [95% CI] |
|---|---|
| Raw S<sub>IIIn</sub>, no model fitted to the outcome | 0.796 [0.748, 0.843] (pilot 0.792; control re-sample 0.786) |
| z<sub>SIIIn</sub> (equation set v1.1), no model fitted to the outcome | 0.765 [0.711, 0.818] |
| Capnogram features with compliance, added to demographics (ΔAUROC) | +0.085 [0.049, 0.120] in the control re-sample; +0.088 [0.059, 0.121] in the full cohort (computed by the analysis scripts, not by this package) |
| Restrictive disease vs NDA (specificity control; 224 vs 3,562) | raw 0.461 [0.422, 0.505]; z<sub>SIIIn</sub> 0.454 [0.415, 0.496]: restrictive slopes are no higher than NDA |

| Fixed rule (recorded moderate+ vs NDA) | Sensitivity | Share of NDA not flagged | PPV (two-group, apparent) | NPV (two-group, apparent; 0.967 if no one is flagged) | NDA flagged | Restrictive flagged |
|---|---|---|---|---|---|---|
| S<sub>IIIn</sub> > NDA 95th age/sex centile (**the flag**) | 0.33 | 0.949 | 0.18 | 0.977 | 5.1% | 5.8% |
| z<sub>SIIIn</sub> ≥ 1.645 (the plan's locked rule) | 0.51 | 0.890 | 0.13 | 0.982 | 11.0% | 9.8% |

PPV and NPV use the moderate+ and NDA groups only, and the NDA group includes untested patients, so they are apparent values. Moderate+ made up 3.3% of these two groups, so flagging no one already gives an NPV of 0.967: the NPV says little.

Across all 4,242 usable adults the centile flag marked 267 (6.3%). Of these, 39 (15%) had recorded moderate+ obstruction, against 2.8% of the cohort, and 73 (27%) had recorded obstruction of some grade, against 11%. It missed 81 of 120 moderate+ cases, so a negative flag means little.

## Install

```bash
pip install "capnospiro[vitaldb] @ git+https://github.com/Axiis123/capnospiro"   # or, from a checkout:
pip install -e ".[vitaldb]"
```

Requires Python ≥ 3.9, numpy, pandas; `vitaldb` only for the VitalDB loader.

## Worked example: a VitalDB case

```console
$ capnospiro case 286
            caseid: 286
            status: ok
           nbreath: 461
               age: 67
               sex: M
                RR: 14
              TVkg: 8.073
             SIIIn: 0.116
           z_SIIIn: 3.316
        z_upstroke: 2.988
           z_alpha: -0.8731
         SIIIn_p05: 0.02014
         SIIIn_p50: 0.04821
         SIIIn_p95: 0.1145
      centile_band: >95th
  above_normal_p95: True
   z_SIIIn_ge_1645: True

FLAG: phase-III slope above the NDA 95th centile for age and sex -> consider spirometry.
```

The program also prints a research-use line, left out here. Case 286's `preop_pft` grade is "Moderate obstructive". Case 4 (`preop_pft` "Normal", 74 y, M) gives S<sub>IIIn</sub> 0.035, band `5th-50th`, and no flag. `capnospiro case 286 --json` prints every field, including the raw features, ventilator numerics, PBW, warnings and `reference_set`. Add `--reference 1.0` to score against the paediatric-inclusive equation set v1.0 (case 286: z<sub>SIIIn</sub> 3.193).

Here is what happens behind the call:

1. The clinical row (age, sex, height, `anestart`, `opstart`) is read from `api.vitaldb.net/cases`.
2. `Primus/CO2` (62.5 Hz) and the Primus numerics are downloaded.
3. The window runs from anaesthesia start + 15 min to min(incision, anaesthesia start + 60 min), clipped to the start of the recording.
4. Breaths are segmented and S<sub>IIIn</sub>, upstroke and α are taken as medians over valid breaths.
5. Ventilator rate and tidal volume are taken as window medians.
6. The z-scores and the sex-specific centile lines are evaluated.

### Python

```python
import capnospiro as cs

r = cs.assess_case(286)                      # VitalDB (network)
r["above_normal_p95"], r["z_SIIIn"]

# Any Primus-like sidestream CO2 waveform (mmHg) at 62.5 Hz, already cut to the analysis window,
# plus age (y), sex (M/F), height (cm), median ventilator rate (/min) and tidal volume (mL):
r = cs.assess_array(co2, age=66, sex="M", height=168, rr=12, tv=480)
print(r["SIIIn"], r["centile_band"], r["above_normal_p95"], r["warnings"])

cs.centile_line(70, "F", "0.95")             # NDA 95th-centile S_IIIn for a 70-year-old woman
cs.use_reference("1.0")                      # switch to equation set v1.0 (default "1.1", adults)
```

```console
$ capnospiro array co2.npy --age 66 --sex M --height 168 --rr 12 --tv 480 [--json]
```

## What is computed

| Output | Definition |
|---|---|
| breath | Run of CO<sub>2</sub> > 0.5 × (window 95th centile), 0.8–6 s long, plateau mean (middle 50% of the run) ≥ 15 mmHg as stored in VitalDB (see caveat 5) |
| `SIIIn` | Slope of a linear fit to the middle 50% of the run ÷ plateau mean (s<sup>−1</sup>), median over breaths |
| `upstroke` | 10%→90% of plateau rise time (phase II, s) |
| `alpha` | Phase-II slope ÷ phase-III slope |
| `status` | `ok` needs ≥150 valid breaths and, when PIP is available, a change in median PIP of no more than 30% between the first and last 5 min |
| `z_*` | (feature − predicted) / (1.4826 × MAD of the residuals in the NDA group), with predicted = OLS on age, (age−60)², sex, height, ventilator rate, TV/kg PBW |
| `SIIIn_p05/p50/p95` | Sex-specific NDA S<sub>IIIn</sub> centile lines at the patient's age (linear quantile regression on age, (age−60)²) |
| `above_normal_p95` | S<sub>IIIn</sub> above the sex-specific NDA 95th centile line: **the flag** |
| `z_SIIIn_ge_1645` | The plan's locked z rule, kept for comparison only (see caveat 1) |
| `warnings` | Unusable case, covariate outside the 1st–99th centile of the NDA group, age < 18, PBW ≤ 0 |

The coefficients are in `src/capnospiro/data/reference_v1_1.json` (default, adults) and `reference_v1.json` (v1.0, selectable). In v1.1 the R² is 0.20–0.22: higher age, male sex, height, ventilator rate and TV/kg go with a higher S<sub>IIIn</sub>.

The NDA centiles rise with age, whereas the awake capnogram of healthy people shows little age dependence (Mieloszyk *et al.*, EMBC 2017); anaesthesia, ventilation and undiagnosed obstruction in older untested patients may each contribute, and they are not separated here.

## Caveats (read these)

**1. Calibration: use the centile flag, not z ≥ 1.645.** The z-scores divide by a robust SD (1.4826 × MAD of residuals). S<sub>IIIn</sub> residuals are heavy-tailed, so z ≥ 1.645 flags **11.0%** of NDA adults (cross-fitted; 9.9% with v1.0) rather than 5%. The 95th-centile lines come from quantile regression (centile-based limits, as GLI uses for spirometry, although GLI fits them by the LMS method) and flag 5% of NDA by construction: 5.1% in-sample and 5.2% when cross-fitted. Treat z as a continuous score and do not read it as a Gaussian probability.

**2. What has and has not been tested on new patients.**
- *Positives were reused.* All 120 usable moderate+ cases in VitalDB (all adults) were used in the pilot, and the same 120 were used in the control re-sample and the full cohort. The later stages add NDA, mild and restrictive cases only. They test stability against new controls, not in new obstructed patients. A test at another centre and on another monitor is still needed.
- *NDA cases scored by their own equation.* The package uses the equation fitted on all 3,560 NDA adults with complete covariates. In the paper, each of them was scored out-of-fold (5-fold cross-fitting). A VitalDB NDA case scored with `capnospiro` is therefore slightly in-sample (median difference 0.02 SD, max 0.29 SD). Other cases are unaffected.
- *Ventilator settings are adjusted for, not used as predictors.* Obstructed patients were ventilated with smaller tidal volumes (6.2–6.3 vs 7.1 mL/kg PBW), and ventilator settings alone (rate, TV/kg and ETCO2) give AUROC 0.637 [0.587, 0.686], so the settings carry label information. They enter only as covariates of the adjustment equations. In the paper, adding them as predictors to the demographic model gives 0.793 against 0.790 (Δ +0.003 [−0.007, 0.014]); with settings in both models the increment of the capnogram features with compliance is +0.082 [0.051, 0.115], and with breath timing and PEEP added as well it is +0.083 [0.052, 0.115] (post hoc).
- *Under-18 controls in the first two stages.* 19 of the 1,521 NDA controls drawn for the pilot and the control re-sample (1.2%) were under 18; those stages came before amendment A3. All full-cohort numbers above are adults only.

**3. Smaller increment at typical settings.** Among patients ventilated at rate 12–15 min<sup>−1</sup> and 6.2–8.1 mL/kg PBW (40 positives), the capnogram features with compliance added +0.049 [0.019, 0.081] AUROC to demographics (demographics 0.816, combined 0.865). In thoracic surgery (23 positives) the increment was +0.036 [−0.031, 0.109]; its interval includes zero.

**4. Data caveats and the two equation sets.** The database value "Normal" is carried by 39 usable paediatric cases, including 10 infants, who cannot perform spirometry; 11 of the 39 have a predicted body weight ≤ 0, which makes TV/kg meaningless and high-leverage in the OLS fits. Equation set **v1.0** (paediatric-inclusive) contains them; the TV/kg coefficient of the S<sub>IIIn</sub> equation then varied 8-fold between folds (0.00035–0.0027). Equation set **v1.1** (default) applies written amendment A3 (age ≥ 18 y, all groups, hashed before any outcome was recomputed): 3,562 NDA adults, 3,560 of them with complete covariates, and the same coefficient is stable across folds (0.0036–0.0040). All obstructed cases are adults, so the positives are unchanged. `capnospiro` warns for age < 18 and PBW ≤ 0. Select v1.0 with `use_reference("1.0")` or `--reference 1.0` to reproduce the v1.0 numbers.

**5. Where it applies.** Adults under general anaesthesia with controlled ventilation; Dräger Primus sidestream CO<sub>2</sub> at 62.5 Hz (VitalDB data are float32); the window from anaesthesia start + 15 min to incision, at most 45 min.
- *CO<sub>2</sub> scale.* The 15 mmHg breath threshold applies to the waveform as stored in VitalDB. One preprint, not reviewed by the VitalDB team, gives the true gain of that track as 0.075 instead of the stored 0.1 (arXiv 2610.29001); if so, 15 mmHg as stored is about 11 mmHg. S<sub>IIIn</sub>, upstroke and α do not depend on the scale; only the breath threshold does. If your waveform is in true mmHg and that gain is right, multiply it by 4/3 before calling `assess_array`; otherwise breaths with a plateau of about 11–15 mmHg are dropped.
- *Not adjusted for.* The published equations do not adjust for PEEP or the inspiratory-to-expiratory ratio (the paper adds them post hoc: z<sub>SIIIn</sub> 0.764 [0.711, 0.819]). Tube size, patient position and any one-lung ventilation before incision are not adjusted for anywhere.
- *Unknown.* The date of the pulmonary function test and smoking status are not in VitalDB. Other monitors, mainstream sensors, spontaneous breathing and other sampling rates are untested.

**6. The comparison group is partly untested.** An unknown share of the NDA group never had a pulmonary function test. This can bias the results in both directions: undiagnosed obstruction among untested patients raises the centiles and lowers the AUROCs and the sensitivity, while untested patients who are healthier than those referred for testing raise the AUROCs. Neither can be sized from the public data. Restrictive patients, all tested, had slopes no higher than NDA (AUROC 0.461 raw, 0.454 z; 5.8% flagged), so the slope does not simply mark referral for testing; this does not show how the slope separates obstruction from a measured-normal test. Every obstructed patient had been tested, so performance in undiagnosed patients is untested.

## Reproducing the features and the flag

```bash
pip install -e ".[test]"
pytest                          # 29 tests: offline + 50 random usable VitalDB cases (seed 2027) re-extracted
CAPNOSPIRO_FULL=1 pytest -s     # + all 5,836 cases (~10–15 min, 10 threads)
```

- `tests/test_features_offline.py` runs the hashed original `features_F_v11.py` (sha256 a6d2c685…6dc8) and the package side by side through the same VitalDB code path on synthetic float32 recordings. The results must be **bit-identical**.
- `tests/test_reference_offline.py` checks both published feature files. **v1.1** against `tests/data/full_cohort_features_A3.csv.gz` (5,783 adults: the paper's 5,625 eligible adults plus 158 development cases, which carry `is_dev` and are excluded from every analysis; the other 3 of the 161 development cases are under 18): z match to 1e-10 for every case scored with the equation fitted on all NDA adults, and the share above the NDA 95th centile is NDA 5.1%, mild 10.1%, moderate+ 32.5%, restrictive 5.8%. **v1.0** against `full_cohort_features.csv.gz` (5,836 cases): NDA 5.1%, mild 9.5%, moderate+ 33.3%, restrictive 4.4%.
- `tests/test_reproduce_vitaldb.py` re-downloads cases and compares every feature, status and numeric with the published file.
  - **50 random usable cases (seed 2027):** all identical (max abs difference 1.8e-12).
  - **All 5,836 cases (run on 2026-12-01):** 5,835 identical to float precision. The exception is case 4431 (NDA), whose alpha is 25.897 here vs 25.886 in the file (0.05%). One of its breaths has a perfectly flat phase III. `np.polyfit` returns a slope of ±1.5e-14 for it, and the sign depends on the BLAS build, so that breath's alpha (±1e15) moves from one end of the sort to the other and the median shifts by half a rank. Every other feature of that case is identical. 46 cases contain such a breath; only this one is affected. The output reports `n_flat_breaths` and warns when it is > 0. The full report is in `reproduction_report_whole_file.json`.

## Reproducing the tables and figures

This package does not compute AUROCs, confidence intervals, logistic models or tables. The scripts below do. They are in `scripts/` unless a folder is given; their inputs are in `data/` and the result files in `results/`. The sha256 of every file is in `SHA256SUMS.txt`, and `number_sources.md` gives the source of each number in the paper. The frozen scripts are kept byte for byte, so `analyse_F.py`, `analyse_F_R1.py`, `run_extract_full.py` and `analyse_full.py` still read from the fixed folders named at the top of each file; put the inputs there or change that line in a copy. With other library versions, the quantile-regression side outputs can move in the last digits (the `centiles` block of `analyse_full.py`; the cross-fitted flag share, 5.22% or 5.25%); in a re-run on 2026-12-25 every AUROC, model, increment and interval came out identical.

| Output in the paper | Script (sha256) | Inputs |
|---|---|---|
| Per-case features | `run_extract_full.py` (56b2a103…8970) with `features_F_v11.py` (a6d2c685…6dc8); the `capnospiro` extractor gives the same values (see the section above) | VitalDB (network: the cases and track tables), `dev_ids_all.json`, and the cached `retest_features_v11.csv` and `retest_templates_v11.npz` |
| Table II A, pilot | `analyse_F.py` (95be60b8…7c3b), run as `python analyse_F.py v11` | `test_sample.csv`, `pilot_F_features_v11.csv` |
| Table II A, control re-sample | `analyse_F_R1.py` (6d0262b3…82d8), run as `python analyse_F_R1.py R1` | `retest_sample.csv`, `retest_features_v11.csv` |
| Table II B–C: full-cohort AUROCs, logistic models, ΔAUROC, robustness | `analyse_full.py` (5ad710dc…1f79), run unchanged after filtering its input `full_pool.csv` to age ≥ 18 (amendment A3; 5,836 → 5,783 rows) | `full_pool.csv`, `full_features_raw.csv`, `cache_check.json` |
| Model-free part of Table II B–C, rebuilt | `analyse_exact.py` (4ffacc28…951a); `python analyse_exact.py <features.csv> <out_prefix> --a3` | `full_cohort_features.csv` |
| Table II D: centile and z operating points | `operating_point.py` (519ebed2…cc7c) with equation set v1.1; `python operating_point.py <dir>/ <out.json>` | `<dir>/` is made by `shim.py` (f8ae3872…413f) from `full_cohort_features_A3.csv` and `full_cohort_results_A3.json` (option `--a3`); output `operating_point_results_A3.json` (44767a14…239b) |
| Tables I–II (LaTeX and CSV) | `make_tables_W4.py` (2c45e691…2a35); `python make_tables_W4.py <dir>/ <operating_point_results_A3.json> <outdir> <posthoc_w9_results.json>` | `<dir>/` holds `full_cohort_results_A3.json` (the version with `robustness`) renamed `full_cohort_results.json`, and `full_cohort_features_A3.csv` renamed `full_cohort_features.csv` |
| Figs. 1–2 | `figures_W4.py` (1410914f…d785); `python figures_W4.py <features.csv> <templates.npz> <outdir>` | `full_cohort_features_A3.csv`, `full_templates_v11.npz` (edab257d…150e) |
| Post hoc: breath timing, PEEP and the fixed-window slope, extraction | `analysis/posthoc_W9/extract_w9.py` (00bd425c…5caa) | VitalDB (network), `features_F_v11.py`, `full_cohort_features_A3.csv` |
| Post hoc: Results D, the demographic checks, age ≥ 40 y and the refitted bootstrap | `analysis/posthoc_W9/posthoc_w9.py` (94416adb…4a43); output `posthoc_w9_results.json` (5131160d…41fa) | `analyse_exact.py`, `analyse_full.py`, `full_cohort_features_A3.csv`, `posthoc_w9_features.csv`, `POSTHOC_W9.md` |
| Post hoc: the increment split by term (Limitation 5) | `analysis/posthoc_W10/posthoc_w10.py` (8d0c69eb…a915); output `posthoc_w10_results.json` (ae3534e4…0112) | `analyse_exact.py`, `analyse_full.py`, `full_cohort_features_A3.csv`, `POSTHOC_W10.md` |
| Post hoc: cases recorded as supine (Results F) | `analysis/supine_check.py` (e8828b51…7763); output `supine_check_results.json` | `full_cohort_features_A3.csv`, `analyse_exact.py`, the VitalDB cases table of 2026-12-04 (sha256 04888ad6…e484, as downloaded; not included here, but https://api.vitaldb.net/cases still returned the same file on 2026-12-25) |

## Plans, amendments and timestamps

The files are in `plans/`, with the hash records `FROZEN_SHA256*.txt`; the two post hoc plans are in `analysis/posthoc_W9/` and `analysis/posthoc_W10/`. The plans were self-locked and hashed, not registered in a public registry. One part was dated but not hashed: the pilot's four pass criteria (second row of the table). A hash fixes a file's content, not its date; the timestamps below come from the original files.

The plans were written and hashed by Claude (Anthropic's AI model). The authors approved the task or the reporting rule of each analysis before it was run. Of the written plans, one, `POSTHOC_W10.md`, was read and approved by both authors before its run. The hashed files keep their original wording, which predates the name NDA (24 Dec. 2026): where they say "Normal", read NDA.

| File | sha256 | Timestamp | What had been seen before it was written |
|---|---|---|---|
| Pilot plan: `PRE_RUN_NOTES.md`; it fixes the implementation and refers to the four pass criteria as "7d", but does not hold them (next row) | 910f18f5…f920 | 2026-11-30 08:18:09 UTC, recorded with its hash | development cases only |
| Pilot pass criteria: `PILOT_CRITERIA_30Nov.md`, section 7d of the authors' project file; dated, not hashed at the time | d922e2c0…7467 (taken on 2026-12-25) | written in a conversation with Claude that was last active 2026-11-30 08:04:19 UTC; this time is in no released file | development cases only |
| Amendment A1 (pilot): analysis window clipped to the start of the recording (`AMENDMENTS.md`, one file for A1 and A2) | f9eca899…7bea | 2026-11-30 08:23:04 UTC, recorded with its hash | exclusion counts; no outcome statistic computed |
| Amendment A2 (pilot): start of the PIP numerics (`AMENDMENTS.md`) | same file as A1 | same as A1 | same as A1 |
| `REVISION_R1.md` (the one revision before the control re-sample) | b43813d6…4fa2 | 2026-11-30 11:12:01 UTC, recorded with its hash | pilot results; no control re-sample case |
| `FULL_COHORT_PLAN.md` | da75b022…fa9c | 2026-11-30 13:02:25 UTC, recorded with its hash | pilot and control re-sample results |
| Amendment A3: adults only, all groups (`AMENDMENT_A3_PROPOSED.md`) | 6821c7b3…8b5c | no later than 2026-12-01 12:42 UTC (when the downloaded copy was saved; no time was recorded with its hash) | exclusion counts only; no outcome recomputed |
| `POSTHOC_W9.md` | a9c6893c…bcb8 | 2026-12-22 09:24 UTC | all full-cohort results; none of the new variables in any analysed case |
| `POSTHOC_W10.md` | 7cc55880…ab76 | 2026-12-23 06:50 UTC; approved by both authors 2026-12-24 08:13 UTC, run 08:14 UTC | all earlier results; not the increment by term |

The supine check followed a rule that was fixed in writing on 2026-12-04, before any of its numbers was seen, but that rule was not hashed.

The centile flag was named in `FULL_COHORT_PLAN.md` section 4.3 as a descriptive output. It is not the plan's rule: it became the flag of this package after the plan's z rule flagged 11.0% of NDA instead of 5%, and it is the rule to test prospectively.

The 161 caseids used for method development (45 moderate+) are in `data/development_caseids.csv`; they were excluded from every analysis, and adding them back gives ΔAUROC +0.077.

`operating_point_results_A3.json` keeps two stale v1.0 strings ("3,601 usable Normal"; boundary case 4607). The file is hashed and left as it is; a note field inside the file explains both. `full_cohort_results_A3.json` still says that at most 13 controls of the first two stages were under 18; that count missed the pilot controls, and the correct number is 19 (caveat 2).

## Citation and licence

Code: MIT. The coefficients and the per-case files in `data/`, `tests/data/` and `analysis/` are taken or derived from VitalDB (CC BY 4.0). Please cite VitalDB: Lee H-C *et al.*, *Sci Data* 9:279 (2022), and the paper: Caden Neo Yi Kang and Neil Sun Yue Kun, "The Routine Anaesthesia Capnogram Discriminates Recorded Airflow Obstruction: Age and Sex Centiles from 3,562 Ventilated Adults" (manuscript in preparation).
