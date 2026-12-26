"""Ventilator-adjusted equations (z-scores) and SIIIn age centiles of adults with no documented abnormality (NDA; VitalDB
``preop_pft`` "Normal", tested or not). "reference" in the names below is a code name, not a claim about healthy lungs."""
from __future__ import annotations

import json
from functools import lru_cache
from importlib import resources

import numpy as np

FEATURES = ('SIIIn', 'upstroke', 'alpha')
LINE_TOL = 1e-9           # a value on the fitted centile line (quantile regression interpolates a few data
                          # points exactly) is not 'above' it; avoids floating-point flips at residual ~1e-17
Z_RULE = 1.645            # locked operating rule of the paper (descriptive; MAD-z is heavy-tailed, see README)


REFERENCE_FILES = {'1.1': 'data/reference_v1_1.json',   # default: adults only (amendment A3), the paper's equation set
                   '1.0': 'data/reference_v1.json'}     # earlier set incl. 39 paediatric "Normal" cases; kept for reproduction
DEFAULT_REFERENCE = '1.1'
_active = DEFAULT_REFERENCE


def use_reference(version: str) -> None:
    """Select the equation set used by every later call ('1.1' default, '1.0' to reproduce the v1.0 numbers)."""
    global _active
    if str(version) not in REFERENCE_FILES:
        raise ValueError(f'unknown equation set {version!r}; choose from {sorted(REFERENCE_FILES)}')
    _active = str(version)


def active_reference() -> str:
    return _active


@lru_cache(maxsize=None)
def _load(version: str) -> dict:
    with resources.files('capnospiro').joinpath(REFERENCE_FILES[version]).open() as f:
        return json.load(f)


def reference_set(version: str | None = None) -> dict:
    """The adjustment equations and centile lines. ``version`` overrides the active set for this call only."""
    return _load(str(version) if version is not None else _active)


def _male(sex) -> float:
    s = str(sex).strip().upper()
    if s in ('M', 'MALE'):
        return 1.0
    if s in ('F', 'FEMALE'):
        return 0.0
    raise ValueError(f'sex must be M or F, got {sex!r}')


def pbw(sex, height_cm: float) -> float:
    """Predicted body weight (kg), ARDSNet formula."""
    return (50 if _male(sex) == 1.0 else 45.5) + 0.91 * (height_cm - 152.4)


def covariates(age, sex, height, rr, tv) -> dict:
    p = float(pbw(sex, height))
    nan = float('nan')
    return dict(age=float(age), age2=(float(age) - 60) ** 2, male=_male(sex), height=float(height),
                RR=float(rr) if rr is not None else nan, TVkg=float(tv) / p if tv is not None else nan, pbw=p)


def predicted(feature: str, cov: dict) -> float:
    eq = reference_set()['reference_equations'][feature]
    names = reference_set()['covariates']
    beta = np.array([eq['coef']['const']] + [eq['coef'][c] for c in names])
    x = np.r_[1.0, [cov[c] for c in names]]
    return float(x @ beta)


def zscores(feats: dict, cov: dict) -> dict:
    """z = (feature - predicted) / sd_ref for SIIIn, upstroke and alpha. NaN if any covariate is missing."""
    out = {}
    for f in FEATURES:
        eq = reference_set()['reference_equations'][f]
        v = feats.get(f, np.nan)
        out['z_' + f] = (v - predicted(f, cov)) / eq['sd_ref'] if np.all(np.isfinite(list(cov.values()))) else np.nan
    return out


def centile_line(age: float, sex=None, q: str = '0.95') -> float:
    """NDA SIIIn centile at ``age`` (sex-specific; pooled if sex is None). q in {'0.05','0.5','0.95'}."""
    lab = 'pooled' if sex is None else ('men' if _male(sex) == 1.0 else 'women')
    p = reference_set()['centiles'][lab][q]
    return p['Intercept'] + p['age'] * age + p['age2'] * (age - 60) ** 2


def centiles(siiin: float, age: float, sex) -> dict:
    """Sex-specific NDA 5th/50th/95th SIIIn centiles at this age, the band the value falls in, and the flag
    'above the NDA 95th centile' (strictly greater than the line, as in FULL_COHORT_PLAN.md 4.3, with LINE_TOL)."""
    p05, p50, p95 = (centile_line(age, sex, q) for q in ('0.05', '0.5', '0.95'))
    if not np.isfinite(siiin):
        band = None
    elif siiin > p95 + LINE_TOL:
        band = '>95th'
    elif siiin > p50:
        band = '50th-95th'
    elif siiin >= p05:
        band = '5th-50th'
    else:
        band = '<5th'
    return dict(SIIIn_p05=p05, SIIIn_p50=p50, SIIIn_p95=p95, centile_band=band,
                above_normal_p95=bool(np.isfinite(siiin) and siiin > p95 + LINE_TOL))


def range_warnings(cov: dict) -> list[str]:
    """Covariates outside the 1st-99th centile of the NDA group (z extrapolates there)."""
    rng = reference_set()['reference_covariate_range_p1_p99']
    w = []
    if cov.get('age', 99) < 18:
        w.append('age < 18: capnospiro is for adults; equation set v1.1 contains adults only (>= 18 y), so z-scores and '
                 'centiles extrapolate (see README, data caveats)')
    if cov.get('pbw', 1) <= 0:
        w.append('predicted body weight <= 0 (height < ~97 cm): TV/kg and z-scores are meaningless')
    for c, (lo, hi) in rng.items():
        v = cov.get(c, np.nan)
        if np.isfinite(v) and not (lo <= v <= hi):
            w.append(f'{c}={v:.3g} outside the NDA 1st-99th centile [{lo}, {hi}]')
    return w
