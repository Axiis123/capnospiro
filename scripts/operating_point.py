"""W2 (Chat 7): clinical operating point of the 'above the Normal 95th age/sex centile' rule, beside the locked
z_SIIIn >= 1.645 rule. DESCRIPTIVE ONLY: the centile rule was pre-specified as descriptive in FULL_COHORT_PLAN.md
4.3 (sha256 da75b022...fa9c); no threshold is tuned. Bootstrap exactly as analyse_full.py section 7 (2,000 stratified
resamples, fresh default_rng(2027) per comparison, percentile CIs).
Usage: python operating_point.py <dir with full_cohort_features.csv and full_cohort_results.json> <out.json>"""
import json, sys
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
from sklearn.model_selection import KFold
from capnospiro.reference import centiles, reference_set

D, OUT = sys.argv[1], sys.argv[2]
C = pd.read_csv(D + 'full_cohort_features.csv'); J = json.load(open(D + 'full_cohort_results.json'))
U = C[C.usable_primary].copy().sort_values('caseid').reset_index(drop=True)
MODP = ('Moderate', 'MixSev')

# ---- flags ----
U['flag_p95'] = [centiles(r.SIIIn, r.age, r.sex)['above_normal_p95'] for r in U.itertuples()]
U['flag_z'] = U.z_SIIIn >= 1.645                 # NaN z -> False, but those rows are dropped for the z rule below
# same flags with the 7-d.p. coefficients printed in full_cohort_results.json (must be identical)
def q95_json(age, sex):
    p = J['centiles']['fits']['men' if sex == 'M' else 'women']['0.95']['coef']
    return p['Intercept'] + p['age'] * age + p['age2'] * (age - 60) ** 2
fj = U.SIIIn.values > np.array([q95_json(a, s) for a, s in zip(U.age, U.sex)]) + 1e-9
same_flags = dict(n_cases_differing=int((fj != U.flag_p95.values).sum()), caseids=U.caseid.values[fj != U.flag_p95.values].tolist(),
                  note='Flags with the full-precision package coefficients vs the 7-d.p. coefficients printed in full_cohort_results.json. '
                       'Case 4607 (Normal, F, 90 y) lies within 1e-6 of the women 95th line (it is an interpolation point of the exact LP '
                       'quantile fit); it is flagged by the package (residual +5e-7) and not by the rounded line. Effect: 1 of 3,601 Normal.')

def boots(y):
    rng = np.random.default_rng(2027); ip, ineg = np.where(y == 1)[0], np.where(y == 0)[0]
    return [np.r_[rng.choice(ip, len(ip)), rng.choice(ineg, len(ineg))] for _ in range(2000)]

def ci(v):
    return round(float(np.nanpercentile(v, 2.5)), 3), round(float(np.nanpercentile(v, 97.5)), 3)

def opp(df, flagcol, pos_grps, prev=None, neg_grps=('Normal',)):
    P = df[df.grp.isin(list(pos_grps) + list(neg_grps))].reset_index(drop=True)
    y = P.grp.isin(pos_grps).astype(int).values; f = P[flagcol].values.astype(bool); B = boots(y)
    def m(ix):
        yy, ff = y[ix], f[ix]
        tp = (ff & (yy == 1)).sum(); fn = (~ff & (yy == 1)).sum(); tn = (~ff & (yy == 0)).sum(); fp = (ff & (yy == 0)).sum()
        se, sp = tp / (tp + fn), tn / (tn + fp)
        o = dict(sens=se, spec=sp, ppv=tp / (tp + fp) if tp + fp else np.nan, npv=tn / (tn + fn))
        if prev is not None:
            o |= dict(ppv_pool=se * prev / (se * prev + (1 - sp) * (1 - prev)), npv_pool=sp * (1 - prev) / (sp * (1 - prev) + (1 - se) * prev))
        return o
    pt = m(np.arange(len(y))); bs = [m(b) for b in B]
    r = {k: dict(est=round(float(v), 3), lo=ci([b[k] for b in bs])[0], hi=ci([b[k] for b in bs])[1]) for k, v in pt.items()}
    return r | dict(n_pos=int(y.sum()), n_neg=int((1 - y).sum()), sample_prev=round(float(y.mean()), 4),
                    tp=int((f & (y == 1)).sum()), fp=int((f & (y == 0)).sum()))

def pct_flag(df, flagcol, grps):
    x = df[df.grp.isin(grps)][flagcol].values.astype(float); rng = np.random.default_rng(2027)
    bs = [x[rng.integers(0, len(x), len(x))].mean() * 100 for _ in range(2000)]
    return dict(pct=round(100 * x.mean(), 1), lo=round(float(np.percentile(bs, 2.5)), 1), hi=round(float(np.percentile(bs, 97.5)), 1), n=len(x))

pool = pd.read_csv(D + 'full_pool.csv'); P0 = pool[~pool.is_dev]        # as analyse_full.py section 7 (unrounded)
nm = P0.preop_pft.isin(['Moderate obstructive', 'Mixed or pure obstructive', 'Severe obstructive']).sum()
prev_pool = float(nm / (nm + (P0.preop_pft == 'Normal').sum()))
GR = {'Normal': ['Normal'], 'Mild': ['Mild'], 'Moderate': ['Moderate'], 'MixSev': ['MixSev'], 'Moderate+': list(MODP), 'Restrictive': ['Restrictive']}
R = dict(
    label='DESCRIPTIVE. Pre-specified as descriptive in FULL_COHORT_PLAN.md 4.3 (sha256 da75b022...fa9c). No threshold tuned. '
          'Not part of the confirmatory chain (7e pilot -> 7f re-test).',
    rules={'centile_p95': 'raw SIIIn > sex-specific Normal 95th centile line at the patient age (linear QuantReg on age, (age-60)^2; '
                          'fitted on all 3,601 usable Normal, so Normal specificity is in-sample, ~0.95 by construction)',
           'z_1645': 'z_SIIIn >= 1.645 (locked rule, FULL_COHORT_PLAN.md 7); Normal z are 5-fold cross-fitted'},
    flag_check_vs_7dp_json_coefficients=same_flags,
    bootstrap='2,000 stratified resamples (positives and negatives separately), fresh numpy default_rng(2027) per comparison, percentile 2.5/97.5',
    pool_prevalence_modplus=prev_pool,
)
Uz = U[U.z_SIIIn.notna()]
for name, col, df in [('centile_p95', 'flag_p95', U), ('z_1645', 'flag_z', Uz)]:
    R[name] = dict(moderate_plus_vs_normal=opp(df, col, MODP, prev_pool),
                   any_obstruction_vs_normal=opp(df, col, ('Mild',) + MODP),
                   pct_flagged={g: pct_flag(df, col, v) for g, v in GR.items()})
# sanity: the z rule must reproduce full_cohort_results.json section 7
jz = J['operating_point_z1645']['moderate_plus_vs_normal']
R['z_1645_matches_chat6_json'] = all(R['z_1645']['moderate_plus_vs_normal'][k] == jz[k] for k in ('sens', 'spec', 'ppv', 'npv', 'ppv_pool', 'npv_pool'))

# agreement between the two rules among moderate+ and Normal (descriptive)
M = Uz[Uz.grp.isin(MODP)]; Nn = Uz[Uz.grp == 'Normal']
R['agreement'] = {g: dict(both=int((d.flag_p95 & d.flag_z).sum()), centile_only=int((d.flag_p95 & ~d.flag_z).sum()),
                          z_only=int((~d.flag_p95 & d.flag_z).sum()), neither=int((~d.flag_p95 & ~d.flag_z).sum()))
                  for g, d in [('Moderate+', M), ('Normal', Nn)]}

# calibration check (NOT pre-specified; reported only as a check of the in-sample 5% Normal flag rate, lesson 1):
# refit the sex-specific 95th lines on 4 folds (the reference-equation folds of analyse_full.py) and apply to the 5th.
N = U[U.grp == 'Normal'].copy(); oof = np.zeros(len(N), bool)
for k in range(5):
    tr, te = N.fold != k, N.fold == k
    for sx in ('M', 'F'):
        d = N[tr & (N.sex == sx)][['SIIIn', 'age']].assign(age2=lambda x: (x.age - 60) ** 2)
        p = smf.quantreg('SIIIn ~ age + age2', d).fit(q=0.95, max_iter=5000).params
        m = (te & (N.sex == sx)).values
        oof[m] = N.SIIIn.values[m] > p['Intercept'] + p['age'] * N.age.values[m] + p['age2'] * (N.age.values[m] - 60) ** 2
R['calibration_check_not_prespecified'] = dict(
    pct_normal_flagged_in_sample=round(100 * N.flag_p95.mean(), 2), pct_normal_flagged_cross_fitted=round(100 * oof.mean(), 2),
    note='5-fold cross-fitted 95th lines (folds = full_cohort_features.csv fold column). Shows the in-sample Normal flag rate is not optimistic.')

json.dump(R, open(OUT, 'w'), indent=1)
show = lambda r: {k: (v['est'], v['lo'], v['hi']) for k, v in r.items() if isinstance(v, dict)}
for name in ('centile_p95', 'z_1645'):
    print(name, 'mod+', show(R[name]['moderate_plus_vs_normal']))
    print(name, 'any ', show(R[name]['any_obstruction_vs_normal']))
    print(name, 'flagged', {g: (v['pct'], v['lo'], v['hi']) for g, v in R[name]['pct_flagged'].items()})
print({k: R[k] for k in ('flag_check_vs_7dp_json_coefficients', 'z_1645_matches_chat6_json', 'agreement', 'calibration_check_not_prespecified')})
