"""Post hoc analysis of paper F: the increment over demographics split by term (S1-S3), exactly as POSTHOC_W10.md
(sha256 7cc55880...ab76, 2026-12-23 06:50 UTC; approved by both authors 2026-12-24 08:13 UTC, before this script was written).
The statistics functions are not retyped: auc_ci is imported from analyse_exact.py; fit_eq, zf, oof, boots, auc_ci, dauc and binary
are taken from the hash-checked source of analyse_full.py (which cannot be imported: it runs on import from fixed paths).
Usage: python posthoc_w10.py <analyse_exact.py> <analyse_full.py> <full_cohort_features_A3.csv> <POSTHOC_W10.md> <out.json>"""
import ast, hashlib, importlib.util, json, sys, warnings
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, KFold

EXACT, FULL, FEAT_CSV, PLAN, OUTJ = sys.argv[1:6]
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
WANT = {EXACT: '4ffacc284bba82aa7b588b994f72d01b481782343b04b671202295c0a6fc951a',
        FULL: '5ad710dc8f8fb005b9566d2354b8cbbf7fc72b5af23c95b478fd3fea5eff1f79',
        FEAT_CSV: '56d6e6ab32700fc5fd403f5997c79dd209ba302f890dc366289a03b420c3d248',
        PLAN: '7cc558800c6fd82ba64033e70381eb6e77fa415b69cd6c5cf9f4707655abab76'}
for p, h in WANT.items():                             # gate 1
    assert sha(p) == h, f'hash mismatch: {p}'

spec = importlib.util.spec_from_file_location('analyse_exact', EXACT); ex = importlib.util.module_from_spec(spec); spec.loader.exec_module(ex)
src = open(FULL).read(); FN = ['fit_eq', 'zf', 'oof', 'boots', 'auc_ci', 'dauc', 'binary']; AS = ['DEM', 'BIN', 'XCOV', 'CAP_R1', 'MODP']
NS = dict(np=np, pd=pd, roc_auc_score=roc_auc_score, LogisticRegression=LogisticRegression, StratifiedKFold=StratifiedKFold)
for node in ast.parse(src).body:                      # definitions only, byte for byte from the frozen file
    names = [node.name] if isinstance(node, ast.FunctionDef) else \
        [n.id for t in getattr(node, 'targets', []) for n in ast.walk(t) if isinstance(n, ast.Name)] if isinstance(node, ast.Assign) else []
    if set(names) & set(FN + AS):
        exec(ast.get_source_segment(src, node), NS)
fit_eq, zf, oof, boots, auc_full, dauc, binary = (NS[f] for f in FN)
DEM, CAP, MODP = NS['DEM'], NS['CAP_R1'], NS['MODP']; CFEAT = ['SIIIn', 'upstroke', 'alpha']
MODELS = {'S1': ['z_SIIIn'], 'S2': ['z_SIIIn', 'z_upstroke', 'z_alpha'], 'S3': ['Ckg']}


def main():
    R = dict(plan_sha256=WANT[PLAN], approved='both authors, 2026-12-24 08:13 UTC', inputs={p.split('/')[-1]: sha(p) for p in [EXACT, FULL, FEAT_CSV]},
             model='claude-opus-5-6', gate_calls=0)
    save = lambda: json.dump(R, open(OUTJ, 'w'), indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))

    def stop(msg):
        R['status'] = 'STOP: ' + msg; save(); sys.exit(R['status'])
    d = ex.prep(pd.read_csv(FEAT_CSV)).sort_values('caseid')
    U = d[d.usable_primary & ~d.is_dev & (d.age >= 18)].reset_index(drop=True)
    for k in ['Thoracic surgery', 'Gynecology', 'Urology']:
        U['dep_' + k[:4]] = (U.department == k).astype(float)

    def gate():                                       # gate 2
        g = ex.auc_ci(U, 'SIIIn', list(MODP), ['Normal']); R['gate_calls'] += 1; R['gate'] = g
        if (g['auc'], g['lo'], g['hi'], g['n_pos'], g['n_neg']) != (0.796, 0.748, 0.843, 120, 3562): stop('AUROC gate failed')
    P, y = binary(U, MODP); B = boots(y)
    gate()
    pdem, pcomb = oof(P, y, DEM), oof(P, y, DEM + CAP)   # gate 3
    gm = dict(demographics=auc_full(pdem, y, B), combined=auc_full(pcomb, y, B), delta=dauc(pcomb, pdem, y, B)); R['gate_models'] = gm
    if (gm['demographics']['auc'], gm['combined']['auc'], gm['delta']['delta'], gm['delta']['lo'], gm['delta']['hi']) != (0.790, 0.879, 0.088, 0.059, 0.121):
        stop('model gate failed')
    ni = U[U.grp == 'Normal'].index.values; nn = U.grp != 'Normal'; dz = 0.0      # gate 4
    for f in CFEAT:
        z = pd.Series(np.nan, index=U.index); b, s, _ = fit_eq(U.loc[ni], f); z[nn] = zf(U[nn], f, b, s)
        for tr, te in KFold(5, shuffle=True, random_state=2027).split(ni):
            b, s, _ = fit_eq(U.loc[ni[tr]], f); z.loc[ni[te]] = zf(U.loc[ni[te]], f, b, s)
        if (z.isna() != U['z_' + f].isna()).any(): stop('z missingness differs')
        dz = max(dz, float((z - U['z_' + f]).abs().max()))
    R['refz_check_max_abs_diff'] = dz
    if dz > 1e-6: stop('frozen z not reproduced')
    R['missing_terms'] = P[CAP].isna().sum().to_dict()

    for m, terms in MODELS.items():
        gate(); p = oof(P, y, DEM + terms)
        R[m] = dict(added=terms, auc=auc_full(p, y, B), delta=dauc(p, pdem, y, B))
    R['S2_interval_includes_0'] = bool(R['S2']['delta']['lo'] <= 0)
    R['status'] = 'STOP: S2 interval includes 0' if R['S2_interval_includes_0'] else 'ok'
    save(); print(json.dumps(R, indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o)))


if __name__ == '__main__':
    warnings.filterwarnings('ignore'); main()
