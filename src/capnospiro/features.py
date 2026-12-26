"""Breath segmentation and capnogram shape features.

This is a refactor of the frozen ``features_F_v11.py`` (sha256 a6d2c685...6dc8). The arithmetic and the order of
operations inside the breath loop are unchanged, so results are identical to the published per-case feature file
(``tests/test_reproduce_vitaldb.py`` checks this on VitalDB).

Definitions (per valid breath, then the median over breaths):

* breath      contiguous run of CO2 > 0.5 * (95th centile of the window); kept if 0.8-6 s long and its plateau
              mean (mean of the middle 50% of the run) is >= 15 mmHg
* SIIIn       slope of a linear fit to the middle 50% of the run, divided by the plateau mean (1/s)
* upstroke    time from the last sample < 10% of the plateau mean (searched back <= 3 s, not before the previous
              breath) to the first sample >= 90% of the plateau mean (s)
* alpha       phase-II slope (0.8 * plateau / upstroke) divided by the raw phase-III slope (dimensionless)
* plat_dur    above-threshold duration (s)
"""
from __future__ import annotations

import numpy as np

FS = 62.5                 # Draeger Primus CO2 waveform rate in VitalDB (Hz)
MIN_DUR_S, MAX_DUR_S = 0.8, 6.0
MIN_PLATEAU_MMHG = 15.0
MIN_BREATHS = 150         # case-level rule (FULL_COHORT_PLAN.md section 2)
MAX_PIP_CHANGE = 0.30     # case-level rule
TPL = (-1.0, 4.0)         # template window around breath onset (s), figures only


def segment_breaths(seg: np.ndarray):
    """Return (starts, ends) sample indices of above-threshold runs. ``seg`` must already be NaN-free."""
    thr = 0.5 * np.nanpercentile(seg, 95)
    hi = seg > thr
    d = np.diff(hi.astype(int))
    st = np.where(d == 1)[0] + 1
    en = np.where(d == -1)[0] + 1
    if len(en) and len(st) and en[0] < st[0]:
        en = en[1:]
    return st, en


def breath_features(co2: np.ndarray, fs: float = FS, return_templates: bool = False) -> dict:
    """Capnogram shape features from a CO2 waveform (mmHg) sampled at ``fs`` Hz.

    ``co2`` is the analysis window only (the VitalDB wrapper cuts anestart+15 min -> min(opstart, anestart+60 min)).
    NaN samples are set to 0, as in v1.1. Returns a dict with nbreath, SIIIn, upstroke, alpha, plat_dur and the
    per-breath arrays (``breaths``); with ``return_templates`` also the median normalised breath (``template``).
    """
    FS_ = fs
    seg = np.nan_to_num(np.asarray(co2))        # dtype kept: VitalDB returns float32, and v1.1 computed in it
    st, en = segment_breaths(seg)
    sl, up, al, dur, tpls = [], [], [], [], []
    prev_end = 0
    for a, b in zip(st, en):
        L = b - a
        if L < FS_ * MIN_DUR_S or L > FS_ * MAX_DUR_S:
            prev_end = b; continue
        y = seg[a + int(0.25 * L):a + int(0.75 * L)]; t = np.arange(len(y)) / FS_
        if len(y) < 10:
            prev_end = b; continue
        P = np.mean(y)
        if P < MIN_PLATEAU_MMHG:
            prev_end = b; continue
        p = np.polyfit(t, y, 1)[0]
        sl.append(p / P)
        dur.append(L / FS_)
        lo = max(prev_end, a - int(3 * FS_))
        pre = seg[lo:a + 1]
        below = np.where(pre < 0.1 * P)[0]
        i90 = np.where(seg[a:b] >= 0.9 * P)[0]
        if len(below) and len(i90):
            i10 = lo + below[-1] + 1; j90 = a + i90[0]
            u = (j90 - i10) / FS_
            if u > 0:
                up.append(u)
                al.append((0.8 * P / u) / p if p != 0 else np.nan)
        if return_templates:
            i0, i1 = a + int(TPL[0] * FS_), a + int(TPL[1] * FS_)
            if i0 >= 0 and i1 <= len(seg):
                tpls.append(seg[i0:i1] / P)
        prev_end = b
    # breaths with a (numerically) flat phase III: alpha = phase-II slope / ~0, whose sign depends on BLAS rounding of
    # polyfit (+/-1e-14). v1.1 semantics are kept (they reproduce the frozen code), but these cases are counted so
    # that the environment-dependence of alpha is visible. SIIIn and upstroke are unaffected.
    n_flat = int(np.sum(np.abs(np.asarray(sl)) < 1e-9)) if sl else 0
    out = dict(nbreath=len(sl), n_flat_breaths=n_flat,
               SIIIn=np.median(sl) if sl else np.nan,
               upstroke=np.nanmedian(up) if up else np.nan,
               alpha=np.nanmedian(al) if len(al) and np.isfinite(al).any() else np.nan,
               plat_dur=np.median(dur) if dur else np.nan,
               breaths=dict(SIIIn=np.asarray(sl), upstroke=np.asarray(up), alpha=np.asarray(al), dur=np.asarray(dur)))
    if return_templates:
        out['template'] = np.median(np.array(tpls), 0) if len(tpls) else None
    return out


def pip_change(pip_1hz: np.ndarray):
    """First-vs-last-5-min median PIP change, measured from the first recorded PIP (amendment A2).
    Returns (pip_first, pip_last, relative_change)."""
    pip = np.asarray(pip_1hz)                   # dtype kept (float32 from VitalDB), as in v1.1
    fp = np.where(np.isfinite(pip))[0]
    pip = pip[fp[0]:] if len(fp) else pip
    p_first = np.nanmedian(pip[:300]) if np.isfinite(pip[:300]).any() else np.nan
    p_last = np.nanmedian(pip[-300:]) if np.isfinite(pip[-300:]).any() else np.nan
    ch = abs(p_last - p_first) / p_first if np.isfinite(p_first) and np.isfinite(p_last) and p_first > 0 else np.nan
    return p_first, p_last, ch


def case_status(nbreath: int, pip_ch=None) -> str:
    """Case-level usability rule of v1.1. ``pip_ch=None`` means PIP was not supplied (array input): only the
    breath-count rule is applied."""
    if nbreath < MIN_BREATHS:
        return 'lt150_breaths'
    if pip_ch is None:
        return 'ok'
    if not np.isfinite(pip_ch):
        return 'no_pip'
    if pip_ch > MAX_PIP_CHANGE:
        return 'pip_change_gt30'
    return 'ok'
