"""Full-cohort analyses exactly as FULL_COHORT_PLAN.md (sha256 da75b022...fa9c). Descriptive / secondary only.
Model, bootstrap and reference-equation code are taken from analyse_F_R1.py (unchanged logic); only the reference set
(all usable Normal, 5-fold cross-fitted) and the analysis list differ, as the plan states."""
import json, numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, KFold
import statsmodels.formula.api as smf
D = '/home/claude/full/'
pool = pd.read_csv(D + 'full_pool.csv'); F = pd.read_csv(D + 'full_features_raw.csv')
A = pool.merge(F, on='caseid', how='left')
assert A.status.notna().all()
GMAP = {'Normal': 'Normal', 'Mild obstructive': 'Mild', 'Moderate obstructive': 'Moderate', 'Mixed or pure obstructive': 'MixSev',
        'Severe obstructive': 'MixSev', 'Mild restrictive': 'Restrictive', 'Moderate restrictive': 'Restrictive', 'Severe restrictive': 'Restrictive'}
A['grp'] = A.preop_pft.map(GMAP)
A['ord'] = A.grp.map({'Normal': 0, 'Mild': 1, 'Moderate': 2, 'MixSev': 3})
A['pbw'] = np.where(A.sex == 'M', 50, 45.5) + 0.91 * (A.height - 152.4); A['TVkg'] = A.TV / A.pbw; A['Ckg'] = A.C / A.pbw
A['male'] = (A.sex == 'M').astype(float); A['age2'] = (A.age - 60) ** 2
for d in ['Thoracic surgery', 'Gynecology', 'Urology']: A['dep_' + d[:4]] = (A.department == d).astype(float)
DEM = ['age', 'male', 'bmi', 'asa', 'dep_Thor', 'dep_Gyne', 'dep_Urol']; BIN = {'male', 'dep_Thor', 'dep_Gyne', 'dep_Urol'}
XCOV = ['age', 'age2', 'male', 'height', 'RR', 'TVkg']; FEAT = ['SIIIn', 'upstroke', 'alpha']
CAP_R1 = ['z_SIIIn', 'z_upstroke', 'z_alpha', 'Ckg']; VENT = ['RR', 'TVkg', 'ETCO2']
V11 = ['SIIIn', 'upstroke', 'alpha', 'ETCO2', 'plat_dur', 'RR', 'TVkg', 'Ckg']
R = {'plan_sha256': 'da75b0224ed3a37ca26d0427b038b19d1382267aa51d86cd31003cff4658fa9c', 'cache_check': json.load(open(D + 'cache_check.json'))}

# ---------------- section 1-2: population and exclusions ----------------
P0 = A[~A.is_dev].copy()
R['pool_by_pft'] = P0.preop_pft.value_counts().to_dict()
R['dev_cases_in_pool'] = A[A.is_dev].preop_pft.value_counts().to_dict()
R['exclusions_by_group'] = pd.crosstab(P0.status, P0.grp).to_dict()
R['feature_source'] = P0.source.value_counts().to_dict()
U = P0[P0.status == 'ok'].copy().sort_values('caseid').reset_index(drop=True)
R['usable'] = U.grp.value_counts().to_dict()

# ---------------- section 3: reference equations, 5-fold cross-fitted on Normal ----------------
def fit_eq(Rf, f):
    r = Rf[[f] + XCOV].dropna(); lo_, hi_ = np.percentile(r[f], [1, 99]); yy_ = np.clip(r[f].values, lo_, hi_)
    Xr = np.c_[np.ones(len(r)), r[XCOV].values]; beta = np.linalg.lstsq(Xr, yy_, rcond=None)[0]
    res = yy_ - Xr @ beta; sdr = 1.4826 * np.median(np.abs(res - np.median(res)))
    return beta, sdr, dict(n=len(r), coef=dict(zip(['const'] + XCOV, np.round(beta, 7).tolist())), sd_robust=round(sdr, 6), r2=round(1 - res.var() / yy_.var(), 3))
def zf(X, f, beta, sdr): return (X[f].values - np.c_[np.ones(len(X)), X[XCOV].values] @ beta) / sdr
NORM = U[U.grp == 'Normal']; EQ = {f: fit_eq(NORM, f) for f in FEAT}
R['reference_equations_all_normal'] = {f: EQ[f][2] for f in FEAT}
U['fold'] = -1
kf = KFold(5, shuffle=True, random_state=2027); ni = NORM.index.values; foldcoef = {f: [] for f in FEAT}
for k, (tr, te) in enumerate(kf.split(ni)):
    U.loc[ni[te], 'fold'] = k
    for f in FEAT:
        b, s, info = fit_eq(U.loc[ni[tr]], f); foldcoef[f].append(info)
        U.loc[ni[te], 'z_' + f] = zf(U.loc[ni[te]], f, b, s)
nn = U.grp != 'Normal'
for f in FEAT: U.loc[nn, 'z_' + f] = zf(U[nn], f, EQ[f][0], EQ[f][1])
R['reference_equations_fold_range'] = {f: {c: [round(min(x['coef'][c] for x in foldcoef[f]), 7), round(max(x['coef'][c] for x in foldcoef[f]), 7)]
                                           for c in ['const'] + XCOV} | {'sd_robust': [min(x['sd_robust'] for x in foldcoef[f]), max(x['sd_robust'] for x in foldcoef[f])]} for f in FEAT}
def add_z(X):
    X = X.copy()
    for f in FEAT: X['z_' + f] = zf(X, f, EQ[f][0], EQ[f][1])
    return X

# ---------------- stats helpers (from analyse_F_R1.py) ----------------
def oof(P, y, cols):
    X = P[cols].astype(float).values; pr = np.zeros(len(y))
    for tr, te in StratifiedKFold(5, shuffle=True, random_state=2027).split(X, y):
        Xtr, Xte = X[tr].copy(), X[te].copy(); med = np.nanmedian(Xtr, 0)
        for j, c in enumerate(cols):
            Xtr[np.isnan(Xtr[:, j]), j] = med[j]; Xte[np.isnan(Xte[:, j]), j] = med[j]
            if c not in BIN:
                lo, hi = np.percentile(Xtr[:, j], [1, 99]); Xtr[:, j] = np.clip(Xtr[:, j], lo, hi); Xte[:, j] = np.clip(Xte[:, j], lo, hi)
        mu, sd = Xtr.mean(0), Xtr.std(0); sd[sd == 0] = 1
        m = LogisticRegression(max_iter=5000, C=1.0).fit((Xtr - mu) / sd, y[tr]); pr[te] = m.predict_proba((Xte - mu) / sd)[:, 1]
    return pr
def boots(y):
    rng = np.random.default_rng(2027); ip, ineg = np.where(y == 1)[0], np.where(y == 0)[0]
    return [np.r_[rng.choice(ip, len(ip)), rng.choice(ineg, len(ineg))] for _ in range(2000)]
def auc_ci(s, y, B):
    s = np.asarray(s, float); ok = np.isfinite(s); a = roc_auc_score(y[ok], s[ok])
    bs = [roc_auc_score(y[b][ok[b]], s[b][ok[b]]) for b in B]
    return dict(auc=round(a, 3), lo=round(np.percentile(bs, 2.5), 3), hi=round(np.percentile(bs, 97.5), 3), n_pos=int(y[ok].sum()), n_neg=int((1 - y[ok]).sum()))
def dauc(a, b, y, B):
    d0 = roc_auc_score(y, a) - roc_auc_score(y, b); bs = [roc_auc_score(y[i], a[i]) - roc_auc_score(y[i], b[i]) for i in B]
    return dict(delta=round(d0, 3), lo=round(np.percentile(bs, 2.5), 3), hi=round(np.percentile(bs, 97.5), 3))
def binary(df, pos_grps, neg_grps=('Normal',)):
    P = df[df.grp.isin(list(pos_grps) + list(neg_grps))].reset_index(drop=True); return P, P.grp.isin(pos_grps).astype(int).values
MODP = ('Moderate', 'MixSev')
def disc(df, delta=True, models=False):
    P, y = binary(df, MODP); B = boots(y); out = dict(SIIIn=auc_ci(P.SIIIn, y, B), z_SIIIn=auc_ci(P.z_SIIIn, y, B))
    if delta or models:
        pd_, pc = oof(P, y, DEM), oof(P, y, DEM + CAP_R1)
        out['demographics'] = auc_ci(pd_, y, B); out['combined'] = auc_ci(pc, y, B); out['delta'] = dauc(pc, pd_, y, B)
    return out

# ---------------- section 4: descriptives ----------------
def desc(X):
    q = lambda v: [round(float(np.nanpercentile(v, p)), 4) for p in (50, 25, 75)] if np.isfinite(v).any() else None
    return dict(n=len(X), SIIIn=q(X.SIIIn), z_SIIIn=q(X.z_SIIIn), z_upstroke=q(X.z_upstroke), z_alpha=q(X.z_alpha), Ckg=q(X.Ckg),
                pct_z_ge_1645=round(100 * float((X.z_SIIIn >= 1.645).sum() / X.z_SIIIn.notna().sum()), 1),
                age=q(X.age), pct_male=round(100 * X.male.mean(), 1), pct_thoracic=round(100 * X.dep_Thor.mean(), 1))
GR = {'Normal': ['Normal'], 'Mild': ['Mild'], 'Moderate': ['Moderate'], 'MixSev': ['MixSev'], 'Moderate+': list(MODP), 'Restrictive': ['Restrictive']}
R['by_group'] = {k: desc(U[U.grp.isin(v)]) for k, v in GR.items()}
O = U[U.ord.notna()]
rs, rz = spearmanr(O.SIIIn, O.ord), spearmanr(O.z_SIIIn, O.ord, nan_policy='omit')
mr = O.groupby('ord').SIIIn.median(); mz = O.groupby('ord').z_SIIIn.median()
R['dose'] = dict(rho_SIIIn=round(rs.statistic, 3), p_SIIIn=float(rs.pvalue), rho_zSIIIn=round(float(rz.statistic), 3), p_zSIIIn=float(rz.pvalue),
                 median_SIIIn_by_ord={int(k): round(v, 4) for k, v in mr.items()}, median_z_by_ord={int(k): round(v, 3) for k, v in mz.items()},
                 monotone_SIIIn=bool(mr.is_monotonic_increasing and mr.nunique() == 4), monotone_z=bool(mz.is_monotonic_increasing and mz.nunique() == 4),
                 n_by_ord=O.ord.value_counts().sort_index().astype(int).to_dict())
# 4.3 centiles
AGES = np.arange(20, 91, 5); CENT = {}; QF = {}
for lab, sub in [('pooled', NORM), ('men', NORM[NORM.sex == 'M']), ('women', NORM[NORM.sex == 'F'])]:
    d_ = sub[['SIIIn', 'age']].dropna(); d_ = d_.assign(age2=(d_.age - 60) ** 2); CENT[lab] = {}; QF[lab] = {}
    for q in (0.05, 0.5, 0.95):
        m = smf.quantreg('SIIIn ~ age + age2', d_).fit(q=q, max_iter=5000); QF[lab][q] = m.params
        CENT[lab][str(q)] = dict(coef={k: round(v, 7) for k, v in m.params.items()},
                                 curve=[round(m.params['Intercept'] + m.params['age'] * a + m.params['age2'] * (a - 60) ** 2, 4) for a in AGES])
    CENT[lab]['n'] = len(d_)
def qline(lab, q, age): p = QF[lab][q]; return p['Intercept'] + p['age'] * age + p['age2'] * (age - 60) ** 2
above = lambda X, lab='pooled': round(100 * float((X.SIIIn > qline(lab, 0.95, X.age)).mean()), 1)
R['centiles'] = dict(ages=AGES.tolist(), fits=CENT,
                     pct_above_normal_p95_pooled={g: above(U[U.grp.isin(v)]) for g, v in GR.items()},
                     pct_above_normal_p95_sex_specific={g: round(100 * float(np.mean(np.r_[(U[U.grp.isin(v) & (U.sex == 'M')].SIIIn > qline('men', .95, U[U.grp.isin(v) & (U.sex == 'M')].age)).values,
                                                                                               (U[U.grp.isin(v) & (U.sex == 'F')].SIIIn > qline('women', .95, U[U.grp.isin(v) & (U.sex == 'F')].age)).values])), 1) for g, v in GR.items()})

# ---------------- section 5: discrimination ----------------
P, y = binary(U, MODP); B = boots(y)
pr = {k: oof(P, y, c) for k, c in dict(age=['age'], demographics=DEM, capno_R1=CAP_R1, combined=DEM + CAP_R1).items()}
R['main'] = dict(n_pos=int(y.sum()), n_neg=int((1 - y).sum()), SIIIn=auc_ci(P.SIIIn, y, B), z_SIIIn=auc_ci(P.z_SIIIn, y, B), age_raw=auc_ci(P.age, y, B),
                 models={k: auc_ci(v, y, B) for k, v in pr.items()}, delta_combined_minus_demo=dauc(pr['combined'], pr['demographics'], y, B),
                 delta_SIIIn_raw_minus_age=dauc(P.SIIIn.values, P.age.values, y, B))
Pm, ym = binary(U, ('Mild',)); Bm = boots(ym)
Pa, ya = binary(U, ('Mild',) + MODP); Ba = boots(ya)
R['mild_vs_normal'] = dict(SIIIn=auc_ci(Pm.SIIIn, ym, Bm), z_SIIIn=auc_ci(Pm.z_SIIIn, ym, Bm))
R['any_obstruction_vs_normal'] = dict(SIIIn=auc_ci(Pa.SIIIn, ya, Ba), z_SIIIn=auc_ci(Pa.z_SIIIn, ya, Ba))

# ---------------- section 6: robustness ----------------
Rb = {}
Rb['6.1_men'] = disc(U[U.sex == 'M']); Rb['6.1_women'] = disc(U[U.sex == 'F'])
Rb['6.2_thoracic'] = disc(U[U.dep_Thor == 1]); Rb['6.2_non_thoracic'] = disc(U[U.dep_Thor == 0])
iq = {c: NORM[c].quantile([.25, .75]).tolist() for c in ['RR', 'TVkg']}
inI = U.RR.between(*iq['RR']) & U.TVkg.between(*iq['TVkg'])
Rb['6.3_vent_within_normal_IQR'] = disc(U[inI]) | dict(iqr={k: [round(v, 3) for v in w] for k, w in iq.items()})
lk = {k: oof(P, y, c) for k, c in dict(VENT=VENT, DEM=DEM, DEM_VENT=DEM + VENT, DEM_CAPR1=DEM + CAP_R1, DEM_CAPR1_VENT=DEM + CAP_R1 + VENT, DEM_V11=DEM + V11).items()}
Rb['6.4_leakage'] = dict(models={k: auc_ci(v, y, B) for k, v in lk.items()},
                         delta_DEM_VENT_minus_DEM=dauc(lk['DEM_VENT'], lk['DEM'], y, B), delta_DEM_CAPR1_minus_DEM=dauc(lk['DEM_CAPR1'], lk['DEM'], y, B),
                         delta_DEM_CAPR1_VENT_minus_DEM_VENT=dauc(lk['DEM_CAPR1_VENT'], lk['DEM_VENT'], y, B), delta_DEM_V11_minus_DEM=dauc(lk['DEM_V11'], lk['DEM'], y, B),
                         univariate_vent={c: round(roc_auc_score(y[P[c].notna()], P[c].dropna()), 3) for c in VENT})
Rb['6.5_window_ge_1800s'] = disc(U[U.win_s >= 1800], delta=False); Rb['6.5_window_lt_1800s'] = disc(U[U.win_s < 1800], delta=False)
add66 = add_z(P0[(P0.status == 'lt150_breaths') & (P0.nbreath >= 50) & (P0.pip_change <= 0.30)])
Rb['6.6_breaths_ge50'] = disc(pd.concat([U, add66])) | dict(n_added=add66.grp.value_counts().to_dict())
add67 = add_z(P0[P0.status == 'pip_change_gt30'])
Rb['6.7_pip_rule_relaxed'] = disc(pd.concat([U, add67])) | dict(n_added=add67.grp.value_counts().to_dict())
DV = A[A.is_dev & (A.status == 'ok')]; add68 = add_z(DV)
Rb['6.8_dev_added_CONTAMINATED'] = disc(pd.concat([U, add68])) | dict(n_added=add68.grp.value_counts().to_dict())
R['robustness'] = Rb

# ---------------- section 7: operating point z_SIIIn >= 1.645 ----------------
def opp(df, pos_grps, prev=None):
    P_, y_ = binary(df[df.z_SIIIn.notna()], pos_grps); f = (P_.z_SIIIn >= 1.645).values; B_ = boots(y_)
    def m(ix):
        yy, ff = y_[ix], f[ix]; tp = (ff & (yy == 1)).sum(); fn = (~ff & (yy == 1)).sum(); tn = (~ff & (yy == 0)).sum(); fp = (ff & (yy == 0)).sum()
        se, sp = tp / (tp + fn), tn / (tn + fp); o = dict(sens=se, spec=sp, ppv=tp / (tp + fp) if tp + fp else np.nan, npv=tn / (tn + fn))
        if prev is not None: o |= dict(ppv_pool=se * prev / (se * prev + (1 - sp) * (1 - prev)), npv_pool=sp * (1 - prev) / (sp * (1 - prev) + (1 - se) * prev))
        return o
    pt = m(np.arange(len(y_))); bs = [m(b) for b in B_]
    return {k: dict(est=round(float(v), 3), lo=round(float(np.nanpercentile([b[k] for b in bs], 2.5)), 3), hi=round(float(np.nanpercentile([b[k] for b in bs], 97.5)), 3)) for k, v in pt.items()} | dict(n_pos=int(y_.sum()), n_neg=int((1 - y_).sum()), sample_prev=round(float(y_.mean()), 3))
prev_pool = float(P0.grp.isin(MODP).sum() / P0.grp.isin(MODP + ('Normal',)).sum())
R['operating_point_z1645'] = dict(moderate_plus_vs_normal=opp(U, MODP, prev_pool), pool_prevalence_modplus_among_normal_plus_modplus=round(prev_pool, 4),
                                  any_obstruction_vs_normal=opp(U, ('Mild',) + MODP),
                                  pct_flagged={g: R['by_group'][g]['pct_z_ge_1645'] for g in GR})

# ---------------- section 8: restrictive specificity control ----------------
Pr, yr = binary(U, ('Restrictive',)); Br = boots(yr)
Pmr, ymr = binary(U, MODP, ('Restrictive',)); Bmr = boots(ymr)
rv, mv = auc_ci(Pr.z_SIIIn, yr, Br), R['main']['z_SIIIn']
R['restrictive_control'] = dict(z_SIIIn_restrictive_vs_normal=rv, SIIIn_restrictive_vs_normal=auc_ci(Pr.SIIIn, yr, Br),
                                z_SIIIn_modplus_vs_restrictive=auc_ci(Pmr.z_SIIIn, ymr, Bmr), SIIIn_modplus_vs_restrictive=auc_ci(Pmr.SIIIn, ymr, Bmr),
                                median_z={'Restrictive': R['by_group']['Restrictive']['z_SIIIn'][0], 'Moderate+': R['by_group']['Moderate+']['z_SIIIn'][0]})
mr_ = R['restrictive_control']['z_SIIIn_modplus_vs_restrictive']
R['restrictive_control']['expectations'] = dict(i_median_restrictive_below_modplus=bool(R['by_group']['Restrictive']['z_SIIIn'][0] < R['by_group']['Moderate+']['z_SIIIn'][0]),
                                                ii_restrictive_auc_lower_CI_nonoverlap=bool(rv['hi'] < mv['lo']), iii_modplus_vs_restrictive_CI_excludes_05=bool(mr_['lo'] > 0.5))

json.dump(R, open(D + 'full_cohort_results.json', 'w'), indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
cols = ['caseid', 'subjectid', 'preop_pft', 'grp', 'ord', 'is_dev', 'status', 'source', 'age', 'sex', 'height', 'weight', 'bmi', 'asa', 'department', 'anestart', 'opstart',
        'win_s', 'nbreath', 'pip_first', 'pip_last', 'pip_change', 'SIIIn', 'upstroke', 'alpha', 'plat_dur', 'ETCO2', 'RR', 'TV', 'C', 'PIP', 'PPLAT', 'pbw', 'TVkg', 'Ckg']
allc = pd.concat([U, add_z(A[~A.caseid.isin(U.caseid)])]).sort_values('caseid')
allc['usable_primary'] = allc.caseid.isin(U.caseid); allc['fold'] = allc.fold.fillna(-1).astype(int)
allc[cols + ['usable_primary', 'fold', 'z_SIIIn', 'z_upstroke', 'z_alpha']].to_csv(D + 'full_cohort_features.csv', index=False)
U.to_csv(D + 'full_usable.csv', index=False)
roc = {k: [list(map(float, z)) for z in roc_curve(y, v)[:2]] for k, v in pr.items()}
roc['SIIIn'] = [list(map(float, z)) for z in roc_curve(y, P.SIIIn.values)[:2]]
json.dump(roc, open(D + 'full_roc.json', 'w'))
print(json.dumps({k: R[k] for k in ['usable', 'main', 'dose', 'restrictive_control', 'operating_point_z1645']}, indent=1, default=str))
