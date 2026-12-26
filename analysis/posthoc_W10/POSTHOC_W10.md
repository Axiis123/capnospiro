# POSTHOC_W10: plan for one post hoc analysis of paper F, the increment split by term (N19)

Written 2026-12-23 06:50 UTC by Claude Opus 5.6 (model ID claude-opus-5-6), before S1, S2 or S3 was computed. **Not to be run until the authors have
read this text and approved it in writing.** The rule comes from W10_RULINGS.md section 6 (23 Dec 2026).
Post hoc and descriptive: every full-cohort result (A3) and every POSTHOC_W9 result was already known when this was written.

## 0. Question, and what was seen before writing
- Question: how much of the full-cohort increment over demographics (+0.088 [0.059, 0.121]) does the slope give when it is added alone, how
  much do the three capnogram features give, and how much does compliance give?
- Seen: raw S_IIIn 0.796 [0.748, 0.843]; z_SIIIn 0.765 [0.711, 0.818]; demographics 0.790; demographics + all four terms 0.879; the four terms
  without demographics 0.803; medians of the terms by grade; all subgroup, ventilator-setting and timing results.
- Not seen: any model that adds only part of the four-term block to demographics. None was found in the scripts and result files
  attached to this chat (checked 2026-12-23 by reading them; nothing was run).

## 1. Population and inputs
- Full cohort: the A3 usable adults of full_cohort_features_A3.csv (usable_primary, not is_dev, age >= 18 y), moderate+ (Moderate, MixSev;
  120) vs Normal (3,562). No new extraction and no new variable. The published columns z_SIIIn, z_upstroke, z_alpha and Ckg are used.
- Input hashes, checked before anything else; any mismatch = stop:
  - full_cohort_features_A3.csv 56d6e6ab32700fc5fd403f5997c79dd209ba302f890dc366289a03b420c3d248
  - analyse_full.py 5ad710dc8f8fb005b9566d2354b8cbbf7fc72b5af23c95b478fd3fea5eff1f79
  - analyse_exact.py 4ffacc284bba82aa7b588b994f72d01b481782343b04b671202295c0a6fc951a

## 2. Models
Base model = demographics, unchanged: age, sex, body-mass index, ASA class, department.
| Model | Terms added to demographics |
|---|---|
| **S1** | z_SIIIn |
| **S2** | z_SIIIn, z_upstroke, z_alpha |
| **S3** | compliance per kg of predicted body weight (Ckg, raw, as in the published model) |

## 3. Method
- Functions taken unchanged from the hash-checked analyse_full.py, as in posthoc_w9.py: oof (out-of-fold logistic regression;
  StratifiedKFold(5, shuffle, 2027); fold-median imputation; winsorising at the 1st/99th centiles; scaling), boots (2,000 stratified resamples,
  default_rng(2027)), auc_ci, dauc, binary. auc_ci of analyse_exact.py is used for the raw-slope gate.
- The same folds and the same resamples as the published +0.088, with out-of-fold predictions held fixed.
- **Result for each of S1, S2, S3:** paired delta AUROC = (demographics + terms) - demographics, percentile 95% CI, three decimals.
- Report only (results file and number_sources.md, not the paper): the AUROC with CI of each of the three models.
- The three increments are not expected to sum to +0.088. They are not tested against each other or against +0.088, and the text makes no
  such comparison.

## 4. Gates (any miss = stop, nothing reported)
1. Input hashes (section 1).
2. Raw S_IIIn = 0.796 [0.748, 0.843], 120/3,562, before the first model and again before each of S1, S2 and S3.
3. oof returns demographics 0.790, combined 0.879, delta +0.088 [0.059, 0.121], before S1.
4. The published z columns are rebuilt from the frozen covariates to within 1e-6.
The extraction gate of POSTHOC_W9.md does not apply, because nothing is extracted.

## 5. Reporting rule
1. All three are reported whatever they are, in Limitation 5 only. Nothing goes into the title, the abstract or the Conclusion.
2. **If the S2 interval includes 0: stop.** The authors are told; the abstract and the Conclusion are not edited; "capnogram features ... add" is
   then unsupported without compliance and goes to a Fable chat.
3. An S1 or S3 interval that includes 0, or S3 larger than S1 or S2, is not a stop. It is reported by the same sentence and pointed out to the
   authors.
Reading of the rule, fixed now: values are compared as the frozen functions return them (three decimals); an interval "includes 0" when its
lower limit is <= 0.

## 6. Text, fixed now
- **Limitation 5** (S1, S2, S3 = delta [CI]):
  - Old: "Fifth, the increment belongs to three capnogram features plus compliance, not to the slope alone. It was +0.049 where"
  - New: "Fifth, the increment belongs to three capnogram features plus compliance; added alone, the slope's z gave S1, the three features S2 and
    compliance S3. The full increment was +0.049 where"
  - The first New sentence is the one fixed in W10_RULINGS.md section 6. "It" becomes "The full increment" because "It" would now point at S3.
- **Methods E**, after "... and refitted both models in each resample.": "A later hashed plan split the increment by term."
- **Acknowledgment:** changed only if the approval of this plan makes "did not approve the written plans beforehand" untrue. It will then say
  that this plan, and no other, was read and approved before it was run, and by whom.

## 7. Nothing else
No other model, subgroup, threshold, feature or test is run under this plan.
