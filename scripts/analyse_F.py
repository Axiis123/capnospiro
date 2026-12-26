"""F kill-pilot statistics (7d + PRE_RUN_NOTES items 5-11). Usage: python -I analyse_F.py v11|v10"""
import sys, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
D = '/home/claude/pilotF/'; V = sys.argv[1]
S = pd.read_csv(D + 'test_sample.csv'); F = pd.read_csv(D + f'pilot_F_features_{V}.csv')
M = S.merge(F, on='caseid')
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
CAP = ['SIIIn', 'upstroke', 'alpha', 'ETCO2', 'plat_dur', 'RR', 'TVkg', 'Ckg']
BIN = {'male', 'dep_Thor', 'dep_Gyne', 'dep_Urol'}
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
R = dict(version=V, exclusions=excl, usable=U.grp.value_counts().to_dict())
R['SIIIn_auc'] = auc_ci(s_siii)
pr = {k: oof(c) for k, c in dict(age=['age'], demographics=DEM, capno_vent=CAP, combined=DEM + CAP).items()}
R['model_auc'] = {k: auc_ci(v) for k, v in pr.items()}
R['delta_combined_minus_demo'] = dauc(pr['combined'], pr['demographics'])
R['delta_SIIIn_raw_vs_age'] = dauc(s_siii, P.age.values)
R['feature_auc_univariate'] = {c: round(roc_auc_score(y[np.isfinite(P[c])], P[c][np.isfinite(P[c])]), 3) for c in CAP + ['age', 'bmi', 'PIP']}
med = U.groupby('grp').SIIIn.median(); medo = U.groupby('ord').SIIIn.median()
rho = spearmanr(U.SIIIn, U.ord)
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
                    overall='KILL' if 'KILL' in cs else 'PASS' if all(c == 'PASS' for c in cs) else 'IN-BETWEEN')
json.dump(R, open(D + f'pilot_F_results_{V}.json', 'w'), indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
print(json.dumps(R, indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o)))
# save ROC curves + per-case table for figures
U.to_csv(D + f'pilot_F_usable_{V}.csv', index=False)
roc = {k: [list(map(float, z)) for z in roc_curve(y, v)[:2]] for k, v in pr.items()}
roc['SIIIn'] = [list(map(float, z)) for z in roc_curve(y, s_siii)[:2]]
json.dump(roc, open(D + f'roc_{V}.json', 'w'))
