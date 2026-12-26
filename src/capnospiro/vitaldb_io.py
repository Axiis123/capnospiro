"""VitalDB loader: reproduces the per-case extraction of features_F_v11.py (window, numerics, PIP rule)."""
from __future__ import annotations

import gzip
import io
import urllib.request
from functools import lru_cache

import numpy as np
import pandas as pd

from .features import FS, breath_features, case_status, pip_change

CO2 = 'Primus/CO2'
NUM = ['Primus/PIP_MBAR', 'Primus/PPLAT_MBAR', 'Primus/COMPLIANCE', 'Primus/TV',
       'Primus/SET_INSP_TM', 'Primus/ETCO2', 'Primus/PEEP_MBAR', 'Primus/RR_CO2']
CASES_URL = 'https://api.vitaldb.net/cases'


@lru_cache(maxsize=1)
def clinical_table() -> pd.DataFrame:
    """VitalDB clinical information table (gzip, UTF-8 with BOM)."""
    raw = urllib.request.urlopen(CASES_URL, timeout=60).read()
    try:
        raw = gzip.decompress(raw)
    except OSError:
        pass
    return pd.read_csv(io.BytesIO(raw), encoding='utf-8-sig')


def case_info(caseid: int) -> dict:
    c = clinical_table()
    row = c[c.caseid == int(caseid)]
    if row.empty:
        raise KeyError(f'caseid {caseid} not in VitalDB clinical table')
    r = row.iloc[0]
    return dict(caseid=int(caseid), age=float(r.age), sex=str(r.sex), height=float(r.height), weight=float(r.weight),
                anestart=float(r.anestart), opstart=float(r.opstart), preop_pft=r.preop_pft, ane_type=r.ane_type,
                department=r.department)


def window(anestart: float, opstart: float):
    """Analysis window in seconds of the recording clock: anestart+15 min -> min(opstart, anestart+60 min),
    start clipped to 0 (amendment A1; VitalDB anestart is usually negative)."""
    w0 = int(anestart + 15 * 60)
    w1 = int(min(opstart, anestart + 60 * 60))
    return max(w0, 0), w1


def extract_case(caseid: int, anestart: float | None = None, opstart: float | None = None,
                 return_templates: bool = False) -> dict:
    """Features for one VitalDB case, identical to features_F_v11.case_features. anestart/opstart are looked up in
    the clinical table if not given. Downloads the case (needs network)."""
    import vitaldb  # optional dependency, imported lazily

    if anestart is None or opstart is None:
        info = case_info(caseid)
        anestart, opstart = info['anestart'], info['opstart']
    out = dict(caseid=int(caseid), status='ok')
    w0, w1 = window(anestart, opstart)
    out['win_s'] = w1 - w0
    if w1 - w0 < 60:
        out['status'] = 'no_window'; return out
    try:
        vf = vitaldb.VitalFile(int(caseid), [CO2] + NUM)   # same track list as v1.1: it sets the recording clock
    except Exception:
        out['status'] = 'load_fail'; return out
    num = pd.DataFrame(vf.to_numpy(NUM, 1), columns=NUM).iloc[w0:w1]
    co2 = vf.to_numpy([CO2], 1 / FS)[:, 0]
    seg = co2[int(w0 * FS):int(w1 * FS)]
    if len(seg) < FS * 60 or np.isfinite(seg).sum() < FS * 60:
        out['status'] = 'no_co2'; return out
    bf = breath_features(seg, FS, return_templates)
    out['nbreath'] = bf['nbreath']; out['n_flat_breaths'] = bf['n_flat_breaths']
    out['pip_first'], out['pip_last'], out['pip_change'] = pip_change(num['Primus/PIP_MBAR'].values)
    out.update(SIIIn=bf['SIIIn'], upstroke=bf['upstroke'], alpha=bf['alpha'], plat_dur=bf['plat_dur'],
               ETCO2=num['Primus/ETCO2'].median(), RR=num['Primus/RR_CO2'].median(),
               TV=num['Primus/TV'].median(), C=num['Primus/COMPLIANCE'].median(),
               PIP=num['Primus/PIP_MBAR'].median(), PPLAT=num['Primus/PPLAT_MBAR'].median())
    out['status'] = case_status(bf['nbreath'], out['pip_change'])
    if return_templates:
        out['template'] = bf['template']
    return out
