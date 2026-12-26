"""Post hoc analyses A, F, G, H of paper F, exactly as POSTHOC_W9.md (sha256 a9c6893c...ebcb8, 2026-12-22 09:24 UTC).
The statistics functions are not retyped: auc_ci is imported from analyse_exact.py, and fit_eq, zf, oof, boots, auc_ci, dauc and
binary are taken from the hash-checked source of analyse_full.py (which cannot be imported: it runs on import from fixed paths).
Usage: python posthoc_w9.py <analyse_exact.py> <analyse_full.py> <full_cohort_features_A3.csv> <posthoc_w9_features.csv> <POSTHOC_W9.md> <out.json>"""
import ast, hashlib, importlib.util, json, sys, warnings
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, KFold

EXACT, FULL, FEAT_CSV, NEW_CSV, PLAN, OUTJ = sys.argv[1:7]
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
WANT = {EXACT: '4ffacc284bba82aa7b588b994f72d01b481782343b04b671202295c0a6fc951a',
        FULL: '5ad710dc8f8fb005b9566d2354b8cbbf7fc72b5af23c95b478fd3fea5eff1f79',
        FEAT_CSV: '56d6e6ab32700fc5fd403f5997c79dd209ba302f890dc366289a03b420c3d248',
        PLAN: 'a9c6893c0dd61e0824260ae8c576a3e2e5452939b94c6def8742e80f1cdebcb8'}
for p, h in WANT.items():
    assert sha(p) == h, f'hash mismatch: {p}'

spec = importlib.util.spec_from_file_location('analyse_exact', EXACT); ex = importlib.util.module_from_spec(spec); spec.loader.exec_module(ex)
src = open(FULL).read(); FN = ['fit_eq', 'zf', 'oof', 'boots', 'auc_ci', 'dauc', 'binary']; AS = ['DEM', 'XCOV', 'CAP_R1', 'MODP']
NS = dict(np=np, pd=pd, roc_auc_score=roc_auc_score, LogisticRegression=LogisticRegression, StratifiedKFold=StratifiedKFold)
for node in ast.parse(src).body:                      # definitions only, byte for byte from the frozen file
    names = [node.name] if isinstance(node, ast.FunctionDef) else \
        [n.id for t in getattr(node, 'targets', []) for n in ast.walk(t) if isinstance(n, ast.Name)] if isinstance(node, ast.Assign) else []
    if set(names) & set(FN + AS):
        exec(ast.get_source_segment(src, node), NS)
fit_eq, zf, oof, boots, auc_full, dauc, binary = (NS[f] for f in FN)
DEM, CAP, MODP = NS['DEM'], NS['CAP_R1'], NS['MODP']; XCOV0 = list(NS['XCOV']); CFEAT = ['SIIIn', 'upstroke', 'alpha']
VENT0 = ['RR', 'TVkg', 'ETCO2']; TIMING = ['Te', 'IE', 'PEEP']
GR = {'Normal': ['Normal'], 'Mild': ['Mild'], 'Moderate': ['Moderate'], 'MixSev': ['MixSev'], 'Moderate+': list(MODP), 'Restrictive': ['Restrictive']}


def load():
    d = ex.prep(pd.read_csv(FEAT_CSV)).sort_values('caseid')
    U = d[d.usable_primary & ~d.is_dev & (d.age >= 18)].reset_index(drop=True)
    for k in ['Thoracic surgery', 'Gynecology', 'Urology']:
        U['dep_' + k[:4]] = (U.department == k).astype(float)
    return U


# ---- H worker: refit both models inside a resample; copies keep the original fold
def _prep_fold(Xtr, Xte, cols):
    med = np.nanmedian(Xtr, 0); Xtr, Xte = Xtr.copy(), Xte.copy()
    for j, c in enumerate(cols):
        Xtr[np.isnan(Xtr[:, j]), j] = med[j]; Xte[np.isnan(Xte[:, j]), j] = med[j]
        if c not in NS['BIN']:
            lo, hi = np.percentile(Xtr[:, j], [1, 99]); Xtr[:, j] = np.clip(Xtr[:, j], lo, hi); Xte[:, j] = np.clip(Xte[:, j], lo, hi)
    mu, sd = Xtr.mean(0), Xtr.std(0); sd[sd == 0] = 1
    return (Xtr - mu) / sd, (Xte - mu) / sd


def refit_oof(X, y, fold, cols, ix):
    Xb, yb, fb = X[ix], y[ix], fold[ix]; pr = np.zeros(len(ix))
    for k in range(5):
        te = fb == k; a, b = _prep_fold(Xb[~te], Xb[te], cols)
        pr[te] = LogisticRegression(max_iter=5000, C=1.0).fit(a, yb[~te]).predict_proba(b)[:, 1]
    return pr, yb


def refit_job(a):
    Xd, Xc, y, fold, ixs = a; out = []
    for ix in ixs:
        pd_, yb = refit_oof(Xd, y, fold, DEM, ix); pc, _ = refit_oof(Xc, y, fold, DEM + CAP, ix)
        out.append((roc_auc_score(yb, pd_), roc_auc_score(yb, pc)))
    return out


def main():
    R = dict(plan_sha256=WANT[PLAN], inputs={p.split('/')[-1]: sha(p) for p in [EXACT, FULL, FEAT_CSV, NEW_CSV]}, model='claude-opus-5-6', gate_calls=0)
    save = lambda: json.dump(R, open(OUTJ, 'w'), indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))

    def stop(msg):
        R['status'] = 'STOP: ' + msg; save(); sys.exit(R['status'])
    U = load()
    N = pd.read_csv(NEW_CSV)
    # ---- extraction gate
    err = N[N.error.notna() & (N.error != '')] if N.error.notna().any() else N.iloc[:0]
    J = U.merge(N, on='caseid', how='left', validate='one_to_one')
    chk = {a: float((J[a] - J[b]).abs().max()) for a, b in [('SIIIn', 'SIIIn_chk'), ('nbreath', 'nbreath_chk'), ('RR', 'RR_chk'), ('TV', 'TV_chk'), ('PIP', 'PIP_chk')]}
    nanbad = {a: int((J[a].isna() != J[b].isna()).sum()) for a, b in [('SIIIn', 'SIIIn_chk'), ('RR', 'RR_chk'), ('TV', 'TV_chk'), ('PIP', 'PIP_chk')]}
    R['extraction_gate'] = dict(n=len(J), n_error=len(err), max_abs_diff=chk, missingness_mismatch=nanbad)
    if len(J) != 4242 or len(err) or max(chk.values()) > 1e-6 or sum(nanbad.values()):
        stop('extraction gate failed')
    U = J
    U['Te'] = 60 / U.set_rate - U.Ti; U.loc[~(U.Te > 0), 'Te'] = np.nan
    U['IE'] = U.Ti / U.Te; U['TeTi'] = U.Te / U.Ti

    def gate():
        g = ex.auc_ci(U, 'SIIIn', list(MODP), ['Normal']); R['gate_calls'] += 1; R['gate'] = g
        if (g['auc'], g['lo'], g['hi'], g['n_pos'], g['n_neg']) != (0.796, 0.748, 0.843, 120, 3562): stop('AUROC gate failed')
    P, y = binary(U, MODP); B = boots(y)
    gate()
    pdem, pcomb = oof(P, y, DEM), oof(P, y, DEM + CAP)
    gm = dict(demographics=auc_full(pdem, y, B), combined=auc_full(pcomb, y, B), delta=dauc(pcomb, pdem, y, B)); R['gate_models'] = gm
    if (gm['demographics']['auc'], gm['combined']['auc'], gm['delta']['delta'], gm['delta']['lo'], gm['delta']['hi']) != (0.790, 0.879, 0.088, 0.059, 0.121):
        stop('model gate failed')
    # ---- missingness
    miss = P[TIMING].isna(); R['missing'] = dict(n=len(P), any=int(miss.any(axis=1).sum()), pct_any=round(100 * float(miss.any(axis=1).mean()), 2),
                                                 by_var=miss.sum().to_dict(), any_moderate_plus=int((miss.any(axis=1) & (y == 1)).sum()),
                                                 SIIIn_fw_missing=int(P.SIIIn_fw.isna().sum()), fw_lt150=int((P.nbreath_fw < 150).sum()), fw_lt150_moderate_plus=int(((P.nbreath_fw < 150) & (y == 1)).sum()))
    if R['missing']['pct_any'] > 10: stop('timing or PEEP missing in > 10%')

    # ---- A1 descriptives
    q = lambda v: [round(float(np.nanpercentile(v, p)), 4) for p in (50, 25, 75)]
    R['A1_by_grade'] = {g: {c: q(U[U.grp.isin(v)][c]) for c in ['Ti', 'set_rate', 'Te', 'TeTi', 'IE', 'pause_pct', 'PEEP', 'PIP', 'SIIIn_fw', 'nbreath_fw']} |
                        dict(n=int(U.grp.isin(v).sum()), pct_PEEP_ge3=round(100 * float((U[U.grp.isin(v)].PEEP >= 3).sum() / U[U.grp.isin(v)].PEEP.notna().sum()), 1),
                             mean_PEEP=round(float(U[U.grp.isin(v)].PEEP.mean()), 2)) for g, v in GR.items()}
    R['A1_univariate_auc_report_only'] = {}
    for c in TIMING:
        gate(); R['A1_univariate_auc_report_only'][c] = ex.auc_ci(U, c, list(MODP), ['Normal'])

    # ---- A2 refitted reference equations
    NORM = U[U.grp == 'Normal']; ni = NORM.index.values
    def refz(U, xcov, suffix):
        NS['XCOV'] = xcov; info = {}
        for f in CFEAT:
            b, s, inf = fit_eq(U.loc[ni], f); info[f] = inf; U[f + suffix] = np.nan
            nn = U.grp != 'Normal'; U.loc[nn, f + suffix] = zf(U[nn], f, b, s)
            for k, (tr, te) in enumerate(KFold(5, shuffle=True, random_state=2027).split(ni)):
                assert (U.loc[ni[te], 'fold'] == k).all()
                b, s, _ = fit_eq(U.loc[ni[tr]], f); U.loc[ni[te], f + suffix] = zf(U.loc[ni[te]], f, b, s)
        NS['XCOV'] = XCOV0; return info
    refz(U, XCOV0, '_z0')                              # check: the frozen covariates must return the published z
    dz = max(float((U[f + '_z0'] - U['z_' + f]).abs().max()) for f in CFEAT); R['refz_check_max_abs_diff'] = dz
    if dz > 1e-6: stop('frozen z not reproduced')
    R['A2_reference_equations'] = refz(U, XCOV0 + TIMING, '_zT')
    gate(); R['A2_z_SIIIn_timing_PEEP'] = ex.auc_ci(U, 'SIIIn_zT', list(MODP), ['Normal'])

    # ---- A3 adjusted increment
    P, y = binary(U, MODP); BASE = DEM + VENT0 + TIMING; CAPT = [f + '_zT' for f in CFEAT] + ['Ckg']
    gate(); pb, pf = oof(P, y, BASE), oof(P, y, BASE + CAPT)
    R['A3_adjusted'] = dict(base=auc_full(pb, y, B), full=auc_full(pf, y, B), delta=dauc(pf, pb, y, B), delta_base_minus_demographics_report_only=dauc(pb, pdem, y, B))
    cc = P[TIMING].notna().all(axis=1).values; Pc = P[cc].reset_index(drop=True); yc = y[cc]; Bc = boots(yc)
    a, b_ = oof(Pc, yc, BASE), oof(Pc, yc, BASE + CAPT); R['A3_complete_cases_report_only'] = dict(n_pos=int(yc.sum()), n_neg=int((1 - yc).sum()), delta=dauc(b_, a, yc, Bc))
    # ---- A4 fixed window
    gate(); R['A4_fixed_window_raw'] = ex.auc_ci(U, 'SIIIn_fw', list(MODP), ['Normal'])

    # ---- F
    D2 = ['age', 'male', 'bmi']; gate(); p2, p2c = oof(P, y, D2), oof(P, y, D2 + CAP)
    R['F1_no_ASA_department'] = dict(demographics=auc_full(p2, y, B), combined=auc_full(p2c, y, B), delta=dauc(p2c, p2, y, B))
    gate(); thr = np.sort(pdem[y == 0])[::-1][180]; f = pdem >= thr
    sens = [f[b][y[b] == 1].mean() for b in B]; tp, fp = int(f[y == 1].sum()), int(f[y == 0].sum())
    ppv = [f[b][y[b] == 1].sum() / f[b].sum() for b in B]; r3 = lambda v: round(float(v), 3); ci = lambda v: dict(lo=r3(np.percentile(v, 2.5)), hi=r3(np.percentile(v, 97.5)))
    R['F2_demographic_rule'] = dict(n_flag_pos=tp, n_flag_normal=fp, pct_normal=r3(100 * fp / (y == 0).sum()), threshold=float(thr),
                                    sens=dict(est=r3(tp / 120)) | ci(sens), ppv_two_group=dict(est=r3(tp / (tp + fp))) | ci(ppv))
    # ---- G
    gate(); R['G_age_ge40_raw'] = ex.auc_ci(U[U.age >= 40], 'SIIIn', list(MODP), ['Normal'])
    save()

    # ---- H refitted bootstrap
    gate(); fold = np.zeros(len(y), int)
    for k, (tr, te) in enumerate(StratifiedKFold(5, shuffle=True, random_state=2027).split(np.zeros((len(y), 1)), y)): fold[te] = k
    Xd, Xc = P[DEM].astype(float).values, P[DEM + CAP].astype(float).values
    p0, _ = refit_oof(Xd, y, fold, DEM, np.arange(len(y))); p1, _ = refit_oof(Xc, y, fold, DEM + CAP, np.arange(len(y)))
    R['H_identity_check_max_abs_diff'] = float(max(np.abs(p0 - pdem).max(), np.abs(p1 - pcomb).max()))
    if R['H_identity_check_max_abs_diff'] > 1e-8: stop('refit code does not reproduce the frozen predictions')
    with ProcessPoolExecutor(2) as px:
        res = np.array(sum(px.map(refit_job, [(Xd, Xc, y, fold, B[i:i + 50]) for i in range(0, 2000, 50)]), []))
    dl = res[:, 1] - res[:, 0]
    R['H_refit_bootstrap'] = dict(delta=gm['delta']['delta'], lo=r3(np.percentile(dl, 2.5)), hi=r3(np.percentile(dl, 97.5)), n_resamples=len(dl), median_resample_delta=r3(np.median(dl)),
                                  median_resample_demographics=r3(np.median(res[:, 0])), median_resample_combined=r3(np.median(res[:, 1])))
    # ---- rule
    D, FWA = R['A3_adjusted']['delta'], R['A4_fixed_window_raw']['auc']
    R['rule_branch'] = 3 if (D['lo'] <= 0 or FWA < 0.70) else 1 if D['delta'] >= 0.050 else 2
    R['status'] = 'ok'; save()
    np.save(OUTJ.replace('.json', '_refit_resamples.npy'), res)
    U[['caseid', 'grp', 'Ti', 'set_rate', 'pause_pct', 'PEEP', 'Te', 'IE', 'SIIIn_fw', 'nbreath_fw'] + [f + '_zT' for f in CFEAT]].to_csv(OUTJ.replace('_results.json', '_percase.csv'), index=False)
    print(json.dumps(R, indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o)))


NS['BIN'] = {'male', 'dep_Thor', 'dep_Gyne', 'dep_Urol'}
if __name__ == '__main__':
    warnings.filterwarnings('ignore'); main()
