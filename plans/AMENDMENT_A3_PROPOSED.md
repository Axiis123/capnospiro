# Amendment A3 (proposed, Chat 7, 2026-12-01): adults only

**Status:** written and hashed in Chat 7 **before any outcome is recomputed**. To be executed in a later chat. It changes the descriptive full cohort (7g) and the published reference set. It does **not** touch the confirmatory pilot or re-test (7e, 7f).

## What was seen before writing this
Counts only, found while building `capnospiro` (the package test compared cross-fitted with all-Normal z for reference Normals and found a few differences of up to 31 SD):
- Usable Normal includes **39 cases aged < 18 y**: 10 infants (0.3–0.8 y), 18 aged 5–13, and 11 aged 16–17. One usable restrictive case is 16 y. **No obstructive case is under 18.**
- **11 usable Normal cases have predicted body weight ≤ 0** (10 infants and one 6-year-old; height < ~97 cm), giving TV/kg values as extreme as −227. The reference OLS winsorises only the outcome, so these are high-leverage points. This explains the 8-fold fold-to-fold range of the TV/kg coefficient already reported in 7g (0.00035–0.0027).
- Infants cannot perform spirometry, so their `preop_pft = Normal` label is not a valid spirometry result.
- No AUROC, ΔAUROC, operating point or centile has been recomputed without these cases.

## Rule
1. Population (FULL_COHORT_PLAN.md section 1) gets one more criterion: **age ≥ 18 y** at surgery, all groups. Expected usable counts: Normal 3,562 (3,560 with complete covariates), Mild 336, Moderate 59, Mixed/Severe 61, Restrictive 224.
2. Everything else is unchanged: `features_F_v11.py`, the R1 recipe, 5-fold cross-fitting (`KFold(5, shuffle=True, random_state=2027)` on the new Normal set), models, bootstrap, robustness list, the operating points (z ≥ 1.645 and the Normal 95th age/sex centile, both descriptive), the restrictive control and its three expectations.
3. Run `analyse_full.py` with this single filter, then `operating_point.py` and `make_tables.py`. Write `full_cohort_results_A3.json`, `operating_point_results_A3.json` and the A3 tables.

## Decided now (before seeing results)
- **The A3 (adult) numbers become the paper's full-cohort numbers, and the A3 coefficients become `capnospiro` reference set v1.1.** Reasons: the use case is adults, infant spirometry labels are invalid, and PBW ≤ 0 makes a covariate undefined.
- The Chat-6 (v1.0) full-cohort numbers are reported in one sentence as a sensitivity analysis ("including 39 paediatric controls: Δ …").
- 7e/7f remain the confirmatory result whatever A3 shows. In the same chat, report how many paediatric Normal cases were in the 7e and 7f control samples (from the pilot and re-test sample files). If there were any, give one line on their effect: the unrevised pilot verdict stands, and any change is reported as a sensitivity analysis only.
- No other filter (covariate winsorisation, height limits) is added.
