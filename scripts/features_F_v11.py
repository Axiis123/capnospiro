"""v1.1 = v1.0 + amendments A1 (negative-index window clip) and A2 (PIP first-5-min from first recorded PIP). Candidate F kill-pilot: frozen per-case feature extraction (IEEE2027.md section 7d).

SIIIn is computed exactly as in pft_k10.py (Chat 3): CO2 NaN->0, breath = CO2 > 0.5*p95
of the window, duration 0.8-6 s, slope of a linear fit over the middle 50% of the
above-threshold segment divided by the mean of that segment, median over breaths.

Additions required by 7d (frozen before any test case is loaded):
  window   anestart+15 min -> min(opstart, anestart+60 min)
  breath   dropped if duration outside 0.8-6 s or plateau mean (mean of middle-50% segment) < 15 mmHg
  case     needs >=150 valid breaths; excluded if median PIP changes >30% between first and last 5 min
Secondary capnogram features (per valid breath, median over breaths):
  upstroke  time from the 10% to the 90% crossing of the breath's plateau mean (phase II)
  alpha     phase-II slope (0.8*P / upstroke, mmHg/s) / phase-III slope (raw mmHg/s)
  plat_dur  above-threshold duration (s)
Ventilator numerics (median over window, 1-s grid): ETCO2, RR_CO2, TV, COMPLIANCE, PIP.
"""
import numpy as np, pandas as pd, vitaldb

FS = 62.5
NUM = ['Primus/PIP_MBAR', 'Primus/PPLAT_MBAR', 'Primus/COMPLIANCE', 'Primus/TV',
       'Primus/SET_INSP_TM', 'Primus/ETCO2', 'Primus/PEEP_MBAR', 'Primus/RR_CO2']
TPL = (-1.0, 4.0)  # breath template window relative to onset (s), for the figure only


def case_features(caseid, anestart, opstart):
    out = dict(caseid=int(caseid), status='ok')
    w0 = int(anestart + 15 * 60)
    w1 = int(min(opstart, anestart + 60 * 60))
    w0 = max(w0, 0)                      # A1: recording starts after anestart+15 min -> clip to recording start
    out['win_s'] = w1 - w0
    if w1 - w0 < 60:
        out['status'] = 'no_window'; return out, None
    try:
        vf = vitaldb.VitalFile(int(caseid), ['Primus/CO2'] + NUM)
    except Exception as e:
        out['status'] = 'load_fail'; return out, None
    num = pd.DataFrame(vf.to_numpy(NUM, 1), columns=NUM).iloc[w0:w1]
    co2 = vf.to_numpy(['Primus/CO2'], 1 / FS)[:, 0]
    seg = co2[int(w0 * FS):int(w1 * FS)]
    if len(seg) < FS * 60 or np.isfinite(seg).sum() < FS * 60:
        out['status'] = 'no_co2'; return out, None
    # ---- SIIIn exactly as pft_k10.py ----
    seg = np.nan_to_num(seg); thr = 0.5 * np.nanpercentile(seg, 95)
    hi = seg > thr; d = np.diff(hi.astype(int)); st = np.where(d == 1)[0] + 1; en = np.where(d == -1)[0] + 1
    if len(en) and len(st) and en[0] < st[0]: en = en[1:]
    sl, up, al, dur, tpls = [], [], [], [], []
    prev_end = 0
    for a, b in zip(st, en):
        L = b - a
        if L < FS * 0.8 or L > FS * 6:
            prev_end = b; continue
        y = seg[a + int(0.25 * L):a + int(0.75 * L)]; t = np.arange(len(y)) / FS
        if len(y) < 10:
            prev_end = b; continue
        P = np.mean(y)
        if P < 15:                       # 7d breath rule
            prev_end = b; continue
        p = np.polyfit(t, y, 1)[0]
        sl.append(p / P)                 # normalised slope (1/s)  == SIIIn per breath
        dur.append(L / FS)
        # ---- phase II upstroke (secondary) ----
        lo = max(prev_end, a - int(3 * FS))
        pre = seg[lo:a + 1]
        below = np.where(pre < 0.1 * P)[0]
        i90 = np.where(seg[a:b] >= 0.9 * P)[0]
        if len(below) and len(i90):
            i10 = lo + below[-1] + 1; j90 = a + i90[0]
            u = (j90 - i10) / FS
            if u > 0:
                up.append(u)
                al.append((0.8 * P / u) / p if p != 0 else np.nan)
        # ---- template for figure ----
        i0, i1 = a + int(TPL[0] * FS), a + int(TPL[1] * FS)
        if i0 >= 0 and i1 <= len(seg):
            tpls.append(seg[i0:i1] / P)
        prev_end = b
    out['nbreath'] = len(sl)
    # PIP stability rule
    pip = num['Primus/PIP_MBAR'].values
    fp = np.where(np.isfinite(pip))[0]   # A2: 'first 5 min' = first 5 min of recorded PIP inside the window
    pip = pip[fp[0]:] if len(fp) else pip
    p_first = np.nanmedian(pip[:300]) if np.isfinite(pip[:300]).any() else np.nan
    p_last = np.nanmedian(pip[-300:]) if np.isfinite(pip[-300:]).any() else np.nan
    out['pip_first'], out['pip_last'] = p_first, p_last
    out['pip_change'] = abs(p_last - p_first) / p_first if np.isfinite(p_first) and np.isfinite(p_last) and p_first > 0 else np.nan
    out.update(SIIIn=np.median(sl) if sl else np.nan,
               upstroke=np.nanmedian(up) if up else np.nan,
               alpha=np.nanmedian(al) if len(al) and np.isfinite(al).any() else np.nan,
               plat_dur=np.median(dur) if dur else np.nan,
               ETCO2=num['Primus/ETCO2'].median(), RR=num['Primus/RR_CO2'].median(),
               TV=num['Primus/TV'].median(), C=num['Primus/COMPLIANCE'].median(),
               PIP=num['Primus/PIP_MBAR'].median(), PPLAT=num['Primus/PPLAT_MBAR'].median())
    if len(sl) < 150:
        out['status'] = 'lt150_breaths'
    elif not np.isfinite(out['pip_change']):
        out['status'] = 'no_pip'
    elif out['pip_change'] > 0.30:
        out['status'] = 'pip_change_gt30'
    tpl = np.median(np.array(tpls), 0) if len(tpls) else None
    return out, tpl
