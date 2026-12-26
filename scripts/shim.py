"""Build the inputs operating_point.py / make_tables.py read from analyse_full.py outputs, for the parts that are
model-free: centile fits (7 d.p., as printed by analyse_full.py), an independently computed z>=1.645 operating point
(cross-check), eligibility counts, and full_pool.csv (the pool rows of the feature file)."""
import json, sys
import numpy as np, pandas as pd
feat, res, outdir, a3 = sys.argv[1], sys.argv[2], sys.argv[3], '--a3' in sys.argv
R = json.load(open(res)); C = pd.read_csv(feat)
C.to_csv(outdir + 'full_cohort_features.csv', index=False)
C[['caseid', 'preop_pft', 'grp', 'is_dev']].to_csv(outdir + 'full_pool.csv', index=False)
MOD = ['Moderate obstructive', 'Mixed or pure obstructive', 'Severe obstructive']
P0 = C[~C.is_dev]; nm = P0.preop_pft.isin(MOD).sum(); prev = float(nm / (nm + (P0.preop_pft == 'Normal').sum()))
# independent z >= 1.645 operating point (own code; same bootstrap scheme as analyse_full.py section 7)
U = C[C.usable_primary & C.z_SIIIn.notna()]; P = U[U.grp.isin(['Normal', 'Moderate', 'MixSev'])].reset_index(drop=True)
y = P.grp.isin(['Moderate', 'MixSev']).values.astype(int); f = (P.z_SIIIn >= 1.645).values
rng = np.random.default_rng(2027); ip, ineg = np.where(y == 1)[0], np.where(y == 0)[0]
B = [np.r_[rng.choice(ip, len(ip)), rng.choice(ineg, len(ineg))] for _ in range(2000)]
def stats(ix):
    yy, ff = y[ix], f[ix]; se = ff[yy == 1].mean(); sp = 1 - ff[yy == 0].mean()
    return dict(sens=se, spec=sp, ppv=yy[ff].mean(), npv=1 - yy[~ff].mean(),
                ppv_pool=se * prev / (se * prev + (1 - sp) * (1 - prev)), npv_pool=sp * (1 - prev) / (sp * (1 - prev) + (1 - se) * prev))
pt = stats(np.arange(len(y))); bs = [stats(b) for b in B]
opz = {k: dict(est=round(float(v), 3), lo=round(float(np.nanpercentile([b[k] for b in bs], 2.5)), 3),
               hi=round(float(np.nanpercentile([b[k] for b in bs], 97.5)), 3)) for k, v in pt.items()}
J = dict(R)
J['centiles'] = dict(fits={s: {q: dict(coef={k: round(v, 7) for k, v in R['centiles'][s][q].items()}) for q in ('0.05', '0.5', '0.95')}
                           for s in ('men', 'women', 'pooled')})
J['operating_point_z1645'] = dict(moderate_plus_vs_normal=opz, source='independent implementation (shim.py), cross-check for operating_point.py')
json.dump(J, open(outdir + 'full_cohort_results.json', 'w'), indent=1, default=float)
print('pool prevalence', prev, 'z1645', {k: v['est'] for k, v in opz.items()})
