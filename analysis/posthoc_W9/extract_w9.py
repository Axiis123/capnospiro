"""POSTHOC_W9.md sections 2-3: extraction of set timing, PEEP and the fixed-window slope for the 4,242 A3 usable adults.
The breath loop repeats features_F_v11.case_features (sha256 a6d2c685...6dc8); its S_IIIn, breath count and numerics are recomputed in the
same pass and must equal the A3 file (extraction gate, checked in posthoc_w9.py).
Usage: python extract_w9.py <dir with features_F_v11.py> <full_cohort_features_A3.csv> <out.csv>"""
import sys, time, warnings
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, sys.argv[1])
import numpy as np, pandas as pd, vitaldb
from features_F_v11 import FS, NUM
warnings.filterwarnings('ignore')
EXTRA = ['Primus/SET_RR_IPPV', 'Primus/SET_INSP_PAUSE']
FW0, FW1, MINRUN = 0.5, 1.5, 1.5


def one(a):
    cid, anes, ops = a
    for k in range(4):
        try:
            return _one(int(cid), anes, ops)
        except Exception as e:
            err = repr(e)[:120]; time.sleep(2 * (k + 1))
    return dict(caseid=int(cid), error=err)


def _one(cid, anes, ops):
    w0 = max(int(anes + 15 * 60), 0); w1 = int(min(ops, anes + 60 * 60))
    vf = vitaldb.VitalFile(cid, ['Primus/CO2'] + NUM + EXTRA)
    num = pd.DataFrame(vf.to_numpy(NUM + EXTRA, 1), columns=NUM + EXTRA).iloc[w0:w1]
    seg = np.nan_to_num(vf.to_numpy(['Primus/CO2'], 1 / FS)[:, 0][int(w0 * FS):int(w1 * FS)])
    hi = seg > 0.5 * np.nanpercentile(seg, 95); d = np.diff(hi.astype(int))
    st = np.where(d == 1)[0] + 1; en = np.where(d == -1)[0] + 1
    if len(en) and len(st) and en[0] < st[0]: en = en[1:]
    sl, fw = [], []
    i0, i1 = int(FW0 * FS), int(FW1 * FS); tf = np.arange(i1 - i0) / FS
    for a, b in zip(st, en):
        L = b - a
        if L < FS * 0.8 or L > FS * 6: continue
        y = seg[a + int(0.25 * L):a + int(0.75 * L)]
        if len(y) < 10: continue
        P = np.mean(y)
        if P < 15: continue
        sl.append(np.polyfit(np.arange(len(y)) / FS, y, 1)[0] / P)
        if L / FS >= MINRUN:
            fw.append(np.polyfit(tf, seg[a + i0:a + i1], 1)[0] / P)
    m = num.median()
    return dict(caseid=cid, nbreath_chk=len(sl), SIIIn_chk=np.median(sl) if sl else np.nan, RR_chk=m['Primus/RR_CO2'], TV_chk=m['Primus/TV'],
                PIP_chk=m['Primus/PIP_MBAR'], SIIIn_fw=np.median(fw) if fw else np.nan, nbreath_fw=len(fw), Ti=m['Primus/SET_INSP_TM'],
                set_rate=m['Primus/SET_RR_IPPV'], pause_pct=m['Primus/SET_INSP_PAUSE'], PEEP=m['Primus/PEEP_MBAR'], error='')


if __name__ == '__main__':
    F = pd.read_csv(sys.argv[2]); U = F[F.usable_primary & ~F.is_dev & (F.age >= 18)].sort_values('caseid')
    t0 = time.time(); rows = []
    with ProcessPoolExecutor(8) as ex:
        for i, r in enumerate(ex.map(one, U[['caseid', 'anestart', 'opstart']].itertuples(index=False, name=None), chunksize=4)):
            rows.append(r)
            if i % 400 == 0: print(i, len(U), round(time.time() - t0), flush=True)
    pd.DataFrame(rows).to_csv(sys.argv[3], index=False); print('done', len(rows), round(time.time() - t0))
