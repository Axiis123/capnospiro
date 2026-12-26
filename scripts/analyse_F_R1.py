"""F RE-TEST statistics = analyse_F.py (Chat 4) + revision R1 (REVISION_R1.md). Usage: python -I analyse_F_R1.py R1|v11"""
import sys, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
D = '/home/claude/retest/'; V = sys.argv[1]
S0 = pd.read_csv(D + 'retest_sample.csv'); F = pd.read_csv(D + 'retest_features_v11.csv')
M0 = S0.merge(F, on='caseid')
M = M0[M0.role.isin(['test_normal_fresh', 'test_mild_chat4', 'test_pos'])].copy()
POS = ['Moderate obstructive', 'Mixed or pure obstructive', 'Severe obstructive']
M['grp'] = np.where(M.preop_pft == 'Normal', 'Normal', np.where(M.preop_pft == 'Mild obstructive', 'Mild', 'Moderate+'))
M['ord'] = M.preop_pft.map({'Normal': 0, 'Mild obstructive': 1, 'Moderate obstructive': 2,
                            'Mixed or pure obstructive': 3, 'Severe obstructive': 3})
excl = pd.crosstab(M.status, M.grp).to_dict()
U = M[M.status == 'ok'].copy()
U['pbw'] = np.where(U.sex == 'M', 50, 45.5) + 0.91 * (U.height - 152.4)
U['TVkg'] = U.TV / U.pbw; U['Ckg'] = U.C / U.pbw
U['male'] = (U.sex == 'M').astype(float)
for d in ['Thoracic surgery', 'Gynecology', 'Urology']: U['dep_' + d[:4]] = (U.department == d).astype(float)
DEM = ['age', 'male', 'bmi', 'asa', 'dep_Thor', 'dep_Gyne', 'dep_Urol']
BIN = {'male', 'dep_Thor', 'dep_Gyne', 'dep_Urol'}
CAP_V11 = ['SIIIn', 'upstroke', 'alpha', 'ETCO2', 'plat_dur', 'RR', 'TVkg', 'Ckg']
# ---- R1: capnogram reference equations fitted on independent reference normals ----
REF = M0[(M0.role == 'reference_normal') & (M0.status == 'ok')].copy()
def _derive(X):
    X['pbw'] = np.where(X.sex == 'M', 50, 45.5) + 0.91 * (X.height - 152.4); X['TVkg'] = X.TV / X.pbw; X['Ckg'] = X.C / X.pbw
    X['male'] = (X.sex == 'M').astype(float); X['age2'] = (X.age - 60) ** 2; return X
REF = _derive(REF); U = _derive(U)
XCOV = ['age', 'age2', 'male', 'height', 'RR', 'TVkg']; REFEQ = {}
for f in ['SIIIn', 'upstroke', 'alpha']:
    r = REF[[f] + XCOV].dropna(); lo_, hi_ = np.percentile(r[f], [1, 99]); yy_ = np.clip(r[f].values, lo_, hi_)
    Xr = np.c_[np.ones(len(r)), r[XCOV].values]; beta = np.linalg.lstsq(Xr, yy_, rcond=None)[0]
    res = yy_ - Xr @ beta; sdr = 1.4826 * np.median(np.abs(res - np.median(res)))
    U['z_' + f] = (U[f].values - np.c_[np.ones(len(U)), U[XCOV].values] @ beta) / sdr
    REFEQ[f] = dict(n=len(r), coef=dict(zip(['const'] + XCOV, np.round(beta, 6).tolist())), sd_robust=round(sdr, 6), r2=round(1 - res.var() / yy_.var(), 3))
CAP_R1 = ['z_SIIIn', 'z_upstroke', 'z_alpha', 'Ckg']
CAP = CAP_R1 if V == 'R1' else CAP_V11
P = U[U.grp != 'Mild'].reset_index(drop=True); y = (P.grp == 'Moderate+').astype(int).values

def oof(cols):
    X = P[cols].astype(float).values; pr = np.zeros(len(y))
    for tr, te in StratifiedKFold(5, shuffle=True, random_state=2027).split(X, y):
        Xtr, Xte = X[tr].copy(), X[te].copy()
        med = np.nanmedian(Xtr, 0)
        for j, c in enumerate(cols):
            Xtr[np.isnan(Xtr[:, j]), j] = med[j]; Xte[np.isnan(Xte[:, j]), j] = med[j]
            if c not in BIN:
                lo, hi = np.percentile(Xtr[:, j], [1, 99]); Xtr[:, j] = np.clip(Xtr[:, j], lo, hi); Xte[:, j] = np.clip(Xte[:, j], lo, hi)
        mu, sd = Xtr.mean(0), Xtr.std(0); sd[sd == 0] = 1
        m = LogisticRegression(max_iter=5000, C=1.0).fit((Xtr - mu) / sd, y[tr])
        pr[te] = m.predict_proba((Xte - mu) / sd)[:, 1]
    return pr

rng = np.random.default_rng(2027); ip, ineg = np.where(y == 1)[0], np.where(y == 0)[0]
BOOT = [np.r_[rng.choice(ip, len(ip)), rng.choice(ineg, len(ineg))] for _ in range(2000)]
def auc_ci(s, yy=y, boot=BOOT):
    ok = np.isfinite(s); a = roc_auc_score(yy[ok], s[ok])
    bs = [roc_auc_score(yy[b][ok[b]], s[b][ok[b]]) for b in boot]
    return dict(auc=round(a, 3), lo=round(np.percentile(bs, 2.5), 3), hi=round(np.percentile(bs, 97.5), 3), n_pos=int(yy[ok].sum()), n_neg=int((1 - yy[ok]).sum()))
def dauc(a, b):
    d0 = roc_auc_score(y, a) - roc_auc_score(y, b)
    bs = [roc_auc_score(y[i], a[i]) - roc_auc_score(y[i], b[i]) for i in BOOT]
    return dict(delta=round(d0, 3), lo=round(np.percentile(bs, 2.5), 3), hi=round(np.percentile(bs, 97.5), 3))

s_siii = P.SIIIn.values
R = dict(version=V, cap_block=CAP, exclusions=excl, usable=U.grp.value_counts().to_dict(), reference_equations=REFEQ, n_reference_ok=len(REF),
         reference_exclusions=M0[M0.role == 'reference_normal'].status.value_counts().to_dict())
R['SIIIn_auc'] = auc_ci(s_siii)
pr = {k: oof(c) for k, c in dict(age=['age'], demographics=DEM, capno_vent=CAP, combined=DEM + CAP).items()}
R['model_auc'] = {k: auc_ci(v) for k, v in pr.items()}
R['delta_combined_minus_demo'] = dauc(pr['combined'], pr['demographics'])
R['delta_SIIIn_raw_vs_age'] = dauc(s_siii, P.age.values)
R['feature_auc_univariate'] = {c: round(roc_auc_score(y[np.isfinite(P[c])], P[c][np.isfinite(P[c])]), 3) for c in CAP + ['age', 'bmi', 'PIP']}
med = U.groupby('grp').SIIIn.median(); medo = U.groupby('ord').SIIIn.median()
rho = spearmanr(U.SIIIn, U.ord)
R['S3_zSIIIn_alone'] = auc_ci(P.z_SIIIn.values)
R['dose'] = dict(median_by_group={k: round(v, 4) for k, v in med.items()}, median_by_ordinal={int(k): round(v, 4) for k, v in medo.items()},
                 n_by_ordinal=U.ord.value_counts().sort_index().to_dict(), rho=round(rho.statistic, 3), p=float(rho.pvalue),
                 monotone=bool(med['Normal'] < med['Mild'] < med['Moderate+']))
mild = U[U.grp != 'Moderate+']; R['SIIIn_auc_mild_vs_normal'] = round(roc_auc_score(mild.grp == 'Mild', mild.SIIIn), 3)
th = (P.department == 'Thoracic surgery').values
def sub(mask):
    r = np.random.default_rng(2027); yy = y[mask]; ss = s_siii[mask]; a, b = np.where(yy == 1)[0], np.where(yy == 0)[0]
    bt = [np.r_[r.choice(a, len(a)), r.choice(b, len(b))] for _ in range(2000)]
    return auc_ci(ss, yy, bt)
R['subgroup'] = dict(thoracic=sub(th), non_thoracic=sub(~th))
R['group_medians'] = U.groupby('grp')[CAP + ['age', 'bmi', 'PIP', 'nbreath', 'win_s']].median().round(4).to_dict()
R['dept_mix'] = pd.crosstab(U.department, U.grp).to_dict()
# ---- verdict ----
A, Dl, NT, rh = R['SIIIn_auc'], R['delta_combined_minus_demo'], R['subgroup']['non_thoracic'], R['dose']
c1 = 'PASS' if A['auc'] >= .75 and A['lo'] >= .70 else 'KILL' if A['auc'] < .70 else 'IN-BETWEEN'
c2 = 'PASS' if Dl['delta'] >= .08 and Dl['lo'] > 0 else 'KILL' if Dl['delta'] < .04 else 'IN-BETWEEN'
c3 = 'PASS' if rh['monotone'] and rh['rho'] >= .20 else 'KILL' if rh['rho'] < .10 else 'IN-BETWEEN'
c4 = 'PASS' if NT['auc'] >= .70 else 'KILL' if NT['auc'] < .65 else 'IN-BETWEEN'
cs = [c1, c2, c3, c4]
R['verdict'] = dict(c1_SIIIn_auc=c1, c2_delta_auc=c2, c3_dose=c3, c4_nonthoracic=c4,
                    overall='PASS' if all(c == 'PASS' for c in cs) else 'KILL (second miss)')
# S2 (secondary): fresh Mild vs fresh Normal, raw SIIIn
FM = M0[(M0.role == 'mild_fresh_secondary') & (M0.status == 'ok')]; FN = U[U.grp == 'Normal']
R['S2_fresh_mild_vs_fresh_normal'] = dict(auc=round(roc_auc_score(np.r_[np.ones(len(FM)), np.zeros(len(FN))], np.r_[FM.SIIIn, FN.SIIIn]), 3), n_mild=len(FM), n_normal=len(FN),
    mild_exclusions=M0[M0.role == 'mild_fresh_secondary'].status.value_counts().to_dict(), median_SIIIn_fresh_mild=round(FM.SIIIn.median(), 4))
json.dump(R, open(D + f'retest_results_{V}.json', 'w'), indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
print(json.dumps(R, indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o)))
# save ROC curves + per-case table for figures
U.to_csv(D + f'retest_usable_{V}.csv', index=False)
roc = {k: [list(map(float, z)) for z in roc_curve(y, v)[:2]] for k, v in pr.items()}
roc['SIIIn'] = [list(map(float, z)) for z in roc_curve(y, s_siii)[:2]]
json.dump(roc, open(D + f'retest_roc_{V}.json', 'w'))
