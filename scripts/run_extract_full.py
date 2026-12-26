"""Full-cohort extraction per FULL_COHORT_PLAN.md sections 1-2, unchanged features_F_v11.py.
Usage: python run_extract_full.py check   -> re-extract 20 cached cases, compare
       python run_extract_full.py run     -> extract all uncached pool cases (+ dev cases for 6.8)"""
import sys, json, time; sys.path.insert(0, '/home/claude/full')
import numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from features_F_v11 import case_features
D = '/home/claude/full/'; Z = '/home/claude/untrusted_zip/'
GRPS = ['Normal', 'Mild obstructive', 'Moderate obstructive', 'Mixed or pure obstructive', 'Severe obstructive',
        'Mild restrictive', 'Moderate restrictive', 'Severe restrictive']
c = pd.read_csv(D + 'cases.csv'); trk = pd.read_csv(D + 'trks.csv')
co2 = set(trk[trk.tname == 'Primus/CO2'].caseid)
dj = json.load(open(Z + 'dev_ids_all.json')); dev = set(int(i) for v in dj.values() for i in v)
g = c[(c.ane_type == 'General') & c.caseid.isin(co2) & c.preop_pft.isin(GRPS) & ((c.opstart - c.anestart) >= 1200)].copy()
g['is_dev'] = g.caseid.isin(dev)
g.to_csv(D + 'full_pool.csv', index=False)
cache = pd.read_csv(Z + 'retest_features_v11.csv')
ctpl = np.load(Z + 'retest_templates_v11.npz')

def work(r):
    for k in range(3):
        try:
            return case_features(r.caseid, r.anestart, r.opstart)
        except Exception as e:
            err = repr(e); time.sleep(2)
    return dict(caseid=int(r.caseid), status='error:' + err[:80]), None

def run(rows_df, nthr=10):
    t0 = time.time(); rows, tpls = [], {}
    with ThreadPoolExecutor(nthr) as ex:
        for i, (o, tpl) in enumerate(ex.map(work, [r for _, r in rows_df.iterrows()])):
            rows.append(o)
            if tpl is not None: tpls[o['caseid']] = tpl
            if i % 250 == 0: print(i, len(rows_df), round(time.time() - t0), flush=True)
    return pd.DataFrame(rows), tpls

if sys.argv[1] == 'check':
    ids = np.random.default_rng(2027).choice(sorted(cache.caseid), 20, replace=False)
    new, _ = run(g[g.caseid.isin(ids)] if g.caseid.isin(ids).all() else c[c.caseid.isin(ids)], 6)
    a = cache.set_index('caseid').loc[sorted(ids)]; b = new.set_index('caseid').loc[sorted(ids)][a.columns]
    num = a.select_dtypes('number').columns
    same_status = (a.status == b.status).all()
    same_num = np.allclose(a[num].values.astype(float), b[num].values.astype(float), equal_nan=True, rtol=1e-9, atol=1e-12)
    print(json.dumps(dict(n=20, ids=[int(i) for i in sorted(ids)], status_identical=bool(same_status), features_identical=bool(same_num))))
    json.dump(dict(n=20, ids=[int(i) for i in sorted(ids)], status_identical=bool(same_status), features_identical=bool(same_num)), open(D + 'cache_check.json', 'w'))
else:
    todo = g[~g.caseid.isin(cache.caseid)]
    print('pool', len(g), 'cached', g.caseid.isin(cache.caseid).sum(), 'to extract', len(todo), flush=True)
    new, tpls = run(todo)
    F = pd.concat([cache[cache.caseid.isin(g.caseid)].assign(source='cache_chat5'), new.assign(source='new_chat6')], ignore_index=True)
    F.to_csv(D + 'full_features_raw.csv', index=False)
    T = {int(i): t for i, t in zip(ctpl['ids'], ctpl['tpl']) if int(i) in set(g.caseid)}; T.update(tpls)
    np.savez_compressed(D + 'full_templates_v11.npz', ids=np.array(list(T)), tpl=np.array(list(T.values())))
    print('done', len(F), F.status.value_counts().to_dict())
