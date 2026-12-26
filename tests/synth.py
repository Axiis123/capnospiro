"""Synthetic Primus-like recordings for offline tests."""
import numpy as np

FS = 62.5


def capnogram(minutes=40, rr=12, slope=0.06, plateau=35.0, seed=0, nan_gaps=True):
    """Square-ish capnogram with a sloped phase III (normalised slope ~ slope /s) and noise."""
    rng = np.random.default_rng(seed)
    n = int(minutes * 60 * FS)
    x = np.zeros(n)
    period = 60 / rr
    t0 = 0.0
    while t0 < minutes * 60 - period:
        T = period * rng.uniform(0.93, 1.07)
        ins, exp = 0.4 * T, 0.6 * T
        a = int((t0 + ins) * FS); b = int((t0 + T) * FS)
        tt = np.arange(b - a) / FS
        up = np.clip(tt / 0.35, 0, 1)
        P = plateau * rng.uniform(0.95, 1.05)
        x[a:b] = up * P * (1 + slope * (tt - exp / 2))
        t0 += T
    x += rng.normal(0, 0.3, n)
    if nan_gaps:
        for _ in range(5):
            i = rng.integers(0, n - 500); x[i:i + rng.integers(20, 400)] = np.nan
    return x


def numerics(seconds, pip=18.0, drift=0.0, seed=0, pip_delay_s=120):
    rng = np.random.default_rng(seed)
    n = int(seconds)
    cols = {
        'Primus/PIP_MBAR': np.round(pip * (1 + drift * np.arange(n) / n) + rng.normal(0, 0.5, n)),
        'Primus/PPLAT_MBAR': np.round(pip - 3 + rng.normal(0, 0.5, n)),
        'Primus/COMPLIANCE': 45 + rng.normal(0, 2, n),
        'Primus/TV': 450 + rng.normal(0, 10, n),
        'Primus/SET_INSP_TM': np.full(n, 1.7),
        'Primus/ETCO2': 34 + rng.normal(0, 1, n),
        'Primus/PEEP_MBAR': np.full(n, 5.0),
        'Primus/RR_CO2': np.round(12 + rng.normal(0, 0.3, n)),
    }
    for k in cols:                      # numerics recorded only every ~7 s, NaN otherwise
        v = cols[k]; m = np.ones(n, bool); m[::7] = False; v[m] = np.nan
    cols['Primus/PIP_MBAR'][:pip_delay_s] = np.nan
    return cols


class FakeVitalFile:
    """Minimal stand-in for vitaldb.VitalFile serving synthetic tracks. Recording length is fixed per case."""
    registry = {}

    def __init__(self, caseid, tracks):
        self.d = self.registry[int(caseid)]
        self.tracks = tracks

    def to_numpy(self, tracks, interval):
        cols = []
        for t in tracks:
            if t == 'Primus/CO2':
                assert abs(interval - 1 / FS) < 1e-12
                cols.append(self.d['co2'])
            else:
                assert interval == 1
                cols.append(self.d['num'][t])
        n = max(len(c) for c in cols)
        return np.column_stack([np.r_[c, np.full(n - len(c), np.nan)] for c in cols]).astype(np.float32)  # as vitaldb
