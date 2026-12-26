"""Post hoc supine check (W8_RULINGS.md section 6b; rule fixed 2026-12-04 before any number was seen).

Population: A3 usable adults in full_cohort_features_A3.csv (usable_primary, not is_dev, age >= 18),
moderate+ (Moderate, MixSev) vs Normal, joined on caseid to the VitalDB cases table, position == "Supine"
exactly (whitespace stripped). Missing position = not supine. No other value is merged in.
Statistic: raw SIIIn AUROC with auc_ci() from analyse_exact.py, imported and called unchanged
(2,000 stratified bootstrap resamples, default_rng(2027), percentile CI).
Gate: the same call on the full A3 set must give 0.796 [0.748, 0.843], 120/3,562, else stop.
Stop rule: if position cannot be joined for > 10% of the 3,682 cases, stop.
Report-only extras: z_SIIIn AUROC (z column as published), usable moderate+/Normal counts per position value.

Usage: python -I supine_check.py <analyse_exact dir> <full_cohort_features_A3.csv> <vitaldb cases .csv.gz> <out.json>
"""
import gzip, io, json, sys, hashlib

lib, feat_path, cases_path, out_path = sys.argv[1:5]
sys.path.insert(0, lib)
import pandas as pd
from analyse_exact import prep, auc_ci  # unchanged (sha256 4ffacc28...951a)

POS, NEG = ['Moderate', 'MixSev'], ['Normal']
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()

d = prep(pd.read_csv(feat_path)).sort_values('caseid').reset_index(drop=True)
U = d[(d.age >= 18) & (~d.is_dev) & (d.usable_primary)].copy()          # the A3 usable set
U = U[U.grp.isin(POS + NEG)].reset_index(drop=True)

out = dict(rule='W8_RULINGS.md 6b (fixed before any number was seen)',
           inputs={'analyse_exact.py': sha(lib + '/analyse_exact.py'), 'features': sha(feat_path),
                   'cases_table': sha(cases_path)})

# ---- gate
g = auc_ci(U, 'SIIIn', POS, NEG)
out['gate_full_A3_raw'] = g
out['gate_full_A3_z_report_only'] = auc_ci(U, 'z_SIIIn', POS, NEG)
if not (g['auc'] == 0.796 and g['lo'] == 0.748 and g['hi'] == 0.843 and g['n_pos'] == 120 and g['n_neg'] == 3562):
    out['status'] = 'STOP: gate failed'; json.dump(out, open(out_path, 'w'), indent=1); sys.exit(out['status'])

# ---- join
raw = open(cases_path, 'rb').read()
try:
    txt = gzip.decompress(raw).decode('utf-8-sig')
except OSError:
    txt = raw.decode('utf-8-sig')
C = pd.read_csv(io.StringIO(txt))[['caseid', 'position']]
out['cases_table_rows'] = int(len(C))
J = U.merge(C, on='caseid', how='left', validate='one_to_one')
unjoined = int(J.position.isna().sum())          # no row in the table or missing position
out['n_cases'] = int(len(J)); out['n_position_missing_or_unjoined'] = unjoined
out['pct_position_missing_or_unjoined'] = round(100 * unjoined / len(J), 2)
if unjoined / len(J) > 0.10:
    out['status'] = 'STOP: position missing for > 10%'; json.dump(out, open(out_path, 'w'), indent=1); sys.exit(out['status'])

J['position'] = J.position.astype('string').str.strip()
out['counts_by_position_report_only'] = {
    str(k): {'moderate+': int(v.grp.isin(POS).sum()), 'Normal': int(v.grp.isin(NEG).sum())}
    for k, v in J.fillna({'position': '(missing)'}).groupby('position')}

S = J[J.position == 'Supine'].reset_index(drop=True)
out['supine_raw_SIIIn'] = auc_ci(S, 'SIIIn', POS, NEG)
out['supine_z_SIIIn_report_only'] = auc_ci(S, 'z_SIIIn', POS, NEG)
r = out['supine_raw_SIIIn']
out['sentence'] = (f"A post hoc check in cases recorded as supine ({r['n_pos']} positives) gave "
                   f"$\\SIII$ {r['auc']:.3f} [{r['lo']:.3f}, {r['hi']:.3f}].")
out['status'] = 'ok'
json.dump(out, open(out_path, 'w'), indent=1)
print(json.dumps(out, indent=1))
