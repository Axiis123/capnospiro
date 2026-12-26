"""Chat 8: the model-free part of analyse_full.py (FULL_COHORT_PLAN.md, sha256 da75b022...fa9c), rebuilt from the
recorded recipe because full_cohort_code.zip was not available. Every quantity here is validated to reproduce the
Chat-6 (v1.0) numbers exactly (Table 2 CSV, reference_v1.json, the z columns of full_cohort_features.csv) before
it is run with the single A3 filter. The logistic-model rows (demographics, combined, delta, leakage) are NOT here:
they need the frozen analyse_full.py.

Usage: python analyse_exact.py <full_cohort_features.csv> <out_prefix> [--a3]
  --a3 : AMENDMENT_A3 (sha256 6821c7b3...8b5c): population gets age >= 18 at surgery, all groups. Nothing else changes.
"""
import json, sys
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import KFold

COV = ['age', 'age2', 'male', 'height', 'RR', 'TVkg']
FEATS = ['SIIIn', 'upstroke', 'alpha']
MODP = ['Moderate', 'MixSev']


def prep(df):
    df = df.copy(); df['age2'] = (df.age - 60) ** 2; df['male'] = (df.sex == 'M').astype(float); return df


def fit_ref(R):
    R = R.dropna(subset=COV); X = np.c_[np.ones(len(R)), R[COV].values]; out = {}
    for f in FEATS:
        lo, hi = np.percentile(R[f], [1, 99]); y = np.clip(R[f].values, lo, hi)
        b = np.linalg.lstsq(X, y, rcond=None)[0]; r = y - X @ b
        out[f] = dict(beta=b, sd_ref=1.4826 * np.median(np.abs(r - np.median(r))), winsor_1_99=[lo, hi], n=len(R),
                      r2=1 - np.var(r) / np.var(y))
    return out


def zsc(eq, df):
    X = np.c_[np.ones(len(df)), df[COV].values]
    return {'z_' + f: (df[f].values - X @ eq[f]['beta']) / eq[f]['sd_ref'] for f in FEATS}


def boots(y):
    rng = np.random.default_rng(2027); ip, ineg = np.where(y == 1)[0], np.where(y == 0)[0]
    return [np.r_[rng.choice(ip, len(ip)), rng.choice(ineg, len(ineg))] for _ in range(2000)]


def auc_ci(S, score, pos, neg):
    # resample the whole comparison (as for raw SIIIn); rows with a missing score are dropped inside each resample
    S = S[S.grp.isin(pos + neg)].reset_index(drop=True)
    y = S.grp.isin(pos).astype(int).values; s = S[score].values; k = np.isfinite(s)
    bs = [roc_auc_score(y[b][np.isfinite(s[b])], s[b][np.isfinite(s[b])]) for b in boots(y)]
    return dict(auc=round(float(roc_auc_score(y[k], s[k])), 3), lo=round(float(np.percentile(bs, 2.5)), 3),
                hi=round(float(np.percentile(bs, 97.5)), 3), n_pos=int(y[k].sum()), n_neg=int((1 - y[k]).sum()))


def run(path, a3):
    d = prep(pd.read_csv(path)).sort_values('caseid').reset_index(drop=True)
    d['in_pop_A3'] = d.age >= 18
    pop = d[d.in_pop_A3] if a3 else d                                   # THE single A3 filter
    nd = pop[~pop.is_dev].copy()
    U = nd[nd.usable_primary].copy()
    # ---- reference equations: all usable Normal, KFold(5, shuffle, 2027) on caseid-sorted Normal
    N = U[U.grp == 'Normal'].sort_values('caseid')
    fold = np.full(len(N), -1)
    for k, (_, te) in enumerate(KFold(5, shuffle=True, random_state=2027).split(N)):
        fold[te] = k
    d['fold'] = -1; d.loc[N.index, 'fold'] = fold
    full = fit_ref(N); folds = [fit_ref(N[fold != k]) for k in range(5)]
    for c in ['z_SIIIn', 'z_upstroke', 'z_alpha']:
        d[c] = np.nan
    rest = d.index.difference(N.index)                       # everything not in the reference set: all-Normal equation
    for c, v in zsc(full, d.loc[rest]).items():
        d.loc[rest, c] = v
    for k in range(5):                                       # reference Normals: out-of-fold
        ix = N.index[fold == k]
        for c, v in zsc(folds[k], d.loc[ix]).items():
            d.loc[ix, c] = v
    # refresh the population views with the new z / fold
    pop = d[d.in_pop_A3] if a3 else d; nd = pop[~pop.is_dev]; U = nd[nd.usable_primary]
    R = dict(amendment='A3: age >= 18 at surgery, all groups (AMENDMENT_A3_PROPOSED.md sha256 6821c7b3...8b5c)' if a3 else 'none (v1.0, Chat 6)',
             scope='Model-free part of analyse_full.py only (rebuilt; validated against v1.0). Logistic-model rows need the frozen analyse_full.py.')
    R['exclusions_by_group'] = {g: nd[nd.grp == g].status.value_counts().to_dict() for g in ['Normal', 'Mild', 'Moderate', 'MixSev', 'Restrictive']}
    R['usable'] = U.grp.value_counts().to_dict()
    R['reference_equations'] = {f: dict(coef=dict(zip(['const'] + COV, map(float, e['beta']))), sd_ref=float(e['sd_ref']),
                                        n=e['n'], r2=float(e['r2']), winsor_1_99=list(map(float, e['winsor_1_99'])))
                                for f, e in full.items()}
    R['reference_fold_coef_range'] = {f: {c: [float(min(fe[f]['beta'][i] for fe in folds)), float(max(fe[f]['beta'][i] for fe in folds))]
                                          for i, c in enumerate(['const'] + COV)} for f in FEATS}
    R['reference_fold_TVkg_SIIIn'] = [float(fe['SIIIn']['beta'][6]) for fe in folds]
    q = N[['RR', 'TVkg']].quantile([.25, .75])
    R['normal_ventilator_IQR'] = dict(RR=q.RR.tolist(), TVkg=q.TVkg.tolist())
    R['reference_covariate_range_p1_p99'] = {c: [round(float(np.nanpercentile(N[c], 1)), 3), round(float(np.nanpercentile(N[c], 99)), 3)]
                                             for c in ['age', 'height', 'RR', 'TVkg']}
    # ---- discrimination without training
    ev = lambda S, pos, neg=['Normal']: dict(SIIIn=auc_ci(S, 'SIIIn', pos, neg), z_SIIIn=auc_ci(S, 'z_SIIIn', pos, neg))
    R['main'] = ev(U, MODP)
    R['mild_vs_normal'] = ev(U, ['Mild'])
    rc = ev(U, ['Restrictive']); mr = ev(U, MODP, ['Restrictive'])
    R['restrictive_control'] = dict(SIIIn_restrictive_vs_normal=rc['SIIIn'], z_SIIIn_restrictive_vs_normal=rc['z_SIIIn'],
                                    SIIIn_modplus_vs_restrictive=mr['SIIIn'], z_SIIIn_modplus_vs_restrictive=mr['z_SIIIn'])
    R['median_z_SIIIn_by_grade'] = {g: round(float(U[U.grp == g].z_SIIIn.median()), 3) for g in ['Normal', 'Mild', 'Moderate', 'MixSev', 'Restrictive']}
    iqr = R['normal_ventilator_IQR']
    inIQR = lambda S: S[S.RR.between(*iqr['RR']) & S.TVkg.between(*iqr['TVkg'])]
    # relaxed usability rules: the usable rows first, then the rows each relaxation adds (bootstrap row order)
    ge50 = pd.concat([U, nd[(nd.status == 'lt150_breaths') & (nd.nbreath >= 50) & (nd.pip_change <= 0.3)]])
    nopip = pd.concat([U, nd[nd.status == 'pip_change_gt30']])
    R['robustness_model_free'] = {
        '6.1_men': ev(U[U.sex == 'M'], MODP), '6.1_women': ev(U[U.sex == 'F'], MODP),
        '6.2_thoracic': ev(U[U.department == 'Thoracic surgery'], MODP), '6.2_non_thoracic': ev(U[U.department != 'Thoracic surgery'], MODP),
        '6.3_vent_within_normal_IQR': ev(inIQR(U), MODP),
        '6.6_breaths_ge50': ev(ge50, MODP), '6.7_pip_rule_relaxed': ev(nopip, MODP),
        'window_ge30min': ev(U[U.win_s >= 1800], MODP), 'window_lt30min': ev(U[U.win_s < 1800], MODP)}
    # ---- sex-specific and pooled Normal SIIIn centile lines (plan 4.3)
    cen = {}
    for lab, S in [('pooled', N), ('men', N[N.sex == 'M']), ('women', N[N.sex == 'F'])]:
        dd = S[['SIIIn', 'age']].assign(age2=lambda x: (x.age - 60) ** 2)
        cen[lab] = {str(qq): {k: float(v) for k, v in smf.quantreg('SIIIn ~ age + age2', dd).fit(q=qq, max_iter=5000).params.items()}
                    for qq in (0.05, 0.5, 0.95)}
        cen[lab]['n'] = len(S)
    R['centiles'] = cen
    line = lambda r, q: (lambda p: p['Intercept'] + p['age'] * r.age + p['age2'] * (r.age - 60) ** 2)(cen['men' if r.sex == 'M' else 'women'][q])
    U = U.assign(above_p95=[r.SIIIn > line(r, '0.95') + 1e-9 for r in U.itertuples()])
    R['pct_above_p95'] = {g: round(100 * U[U.grp.isin(v)].above_p95.mean(), 1) for g, v in
                          [('Normal', ['Normal']), ('Mild', ['Mild']), ('Moderate+', MODP), ('Restrictive', ['Restrictive'])]}
    R['n_paediatric'] = dict(usable_by_grp=d[d.usable_primary & ~d.is_dev & (d.age < 18)].grp.value_counts().to_dict(),
                             usable_normal_lt18_cache_chat5=int((d.usable_primary & ~d.is_dev & (d.age < 18) & (d.grp == 'Normal') & (d.source == 'cache_chat5')).sum()))
    return d, R


if __name__ == '__main__':
    src, pre = sys.argv[1], sys.argv[2]; a3 = '--a3' in sys.argv
    d, R = run(src, a3)
    out = d.drop(columns=['age2', 'male', 'in_pop_A3'])
    if a3:
        out = out[d.in_pop_A3.values]
    out.to_csv(pre + '_features.csv', index=False)
    json.dump(R, open(pre + '_results.json', 'w'), indent=1, default=float)
    print(json.dumps({k: R[k] for k in ['usable', 'main', 'restrictive_control', 'pct_above_p95', 'n_paediatric']}, default=float))
