"""High-level API: one call per patient, returning features, z-scores, centiles and flags."""
from __future__ import annotations

import numpy as np

from .features import FS, breath_features, case_status, pip_change
from .reference import Z_RULE, active_reference, centiles, covariates, range_warnings, zscores

DISCLAIMER = ('Research use only. Case-finding prompt ("consider spirometry"), not a diagnosis. Derived and evaluated at one '
              'centre (VitalDB, Seoul), Draeger Primus sidestream CO2 at 62.5 Hz, mechanically ventilated adults (equation set v1.1: adults only). '
              'NDA: no documented abnormality (includes patients with no test on record).')


def _finish(feats: dict, age, sex, height, rr, tv) -> dict:
    cov = covariates(age, sex, height, rr, tv)
    out = dict(feats)
    out.update(age=float(age), sex=str(sex).upper()[0], height=float(height), RR=float(rr) if rr is not None else np.nan,
               TV=float(tv) if tv is not None else np.nan, pbw=cov['pbw'], TVkg=cov['TVkg'])
    warns = range_warnings(cov)
    cov.pop('pbw')
    out.update(zscores(feats, cov))
    out.update(centiles(feats.get('SIIIn', np.nan), float(age), sex))
    z = out['z_SIIIn']
    out['z_SIIIn_ge_1645'] = bool(np.isfinite(z) and z >= Z_RULE)
    if out.get('n_flat_breaths', 0) > 0:
        warns.append(f"{out['n_flat_breaths']} breath(s) with a flat phase III: alpha (and z_alpha) may differ slightly "
                     'between numerical libraries; S_IIIn is unaffected')
    if out.get('status') != 'ok':
        warns.insert(0, f"case status '{out.get('status')}': fails the usability rule; outputs are not interpretable")
    out['reference_set'] = active_reference()
    out['warnings'] = warns
    out['disclaimer'] = DISCLAIMER
    return out


def assess_array(co2, age: float, sex: str, height: float, rr: float, tv: float, fs: float = FS,
                 pip_1hz=None) -> dict:
    """Assess a CO2 waveform (mmHg) already cut to the analysis window (as in the paper: anaesthesia start + 15 min to
    incision, max 45 min). ``rr`` = median ventilator rate (/min), ``tv`` = median tidal volume (mL). Optional
    ``pip_1hz`` (peak pressure at 1 Hz) enables the PIP-stability rule."""
    if fs != FS:
        import warnings
        warnings.warn(f'fs={fs} Hz: features and adjustment equations were derived at {FS} Hz only.')
    bf = breath_features(co2, fs)
    feats = {k: bf[k] for k in ('nbreath', 'n_flat_breaths', 'SIIIn', 'upstroke', 'alpha', 'plat_dur')}
    pch = None
    if pip_1hz is not None:
        feats['pip_first'], feats['pip_last'], pch = pip_change(pip_1hz)
        feats['pip_change'] = pch
    feats['status'] = case_status(bf['nbreath'], pch)
    return _finish(feats, age, sex, height, rr, tv)


def assess_case(caseid: int) -> dict:
    """Download VitalDB case ``caseid`` and assess it (network needed; ``pip install capnospiro[vitaldb]``)."""
    from .vitaldb_io import case_info, extract_case
    info = case_info(caseid)
    feats = extract_case(caseid, info['anestart'], info['opstart'])
    feats['preop_pft'] = info['preop_pft']
    if info['ane_type'] != 'General':
        feats.setdefault('notes', []).append('not general anaesthesia')
    if feats.get('status') in ('no_window', 'load_fail', 'no_co2'):
        feats.update(SIIIn=np.nan, upstroke=np.nan, alpha=np.nan, RR=np.nan, TV=np.nan)
    return _finish(feats, info['age'], info['sex'], info['height'], feats.get('RR'), feats.get('TV'))
