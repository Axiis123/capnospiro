import gzip
import os
import socket
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

HERE = Path(__file__).parent
FEATURE_COLS = ['win_s', 'nbreath', 'pip_first', 'pip_last', 'pip_change', 'SIIIn', 'upstroke', 'alpha', 'plat_dur',
                'ETCO2', 'RR', 'TV', 'C', 'PIP', 'PPLAT']


@pytest.fixture(scope='session')
def cohort():
    """Published per-case features (full_cohort_features.csv, 5,836 cases; z from equation set v1.0)."""
    with gzip.open(HERE / 'data' / 'full_cohort_features.csv.gz') as f:
        return pd.read_csv(f)


@pytest.fixture(scope='session')
def cohort_a3():
    """Amendment A3 file (full_cohort_features_A3.csv): the 5,783 pool cases aged >= 18 y; same features,
    z and folds re-derived from the adult NDA group (equation set v1.1)."""
    with gzip.open(HERE / 'data' / 'full_cohort_features_A3.csv.gz') as f:
        return pd.read_csv(f)


@pytest.fixture
def ref_v10():
    from capnospiro.reference import active_reference, use_reference
    old = active_reference(); use_reference('1.0'); yield; use_reference(old)


def _online():
    try:
        socket.create_connection(('api.vitaldb.net', 443), timeout=5).close()
        return True
    except OSError:
        return False


def pytest_collection_modifyitems(config, items):
    online = _online()
    full = os.environ.get('CAPNOSPIRO_FULL') == '1'
    for it in items:
        if 'network' in it.keywords and not online:
            it.add_marker(pytest.mark.skip(reason='VitalDB not reachable'))
        if 'slow' in it.keywords and not full:
            it.add_marker(pytest.mark.skip(reason='set CAPNOSPIRO_FULL=1 to re-extract all 5,836 cases'))


def diffs(new: dict, ref: pd.Series) -> list:
    """All disagreements between a re-extracted case and the published row (empty list = identical to float precision)."""
    out = []
    if new['status'] != ref['status']:
        out.append(dict(caseid=int(ref.caseid), col='status', new=new['status'], ref=ref['status']))
    for c in FEATURE_COLS:
        a, b = new.get(c, np.nan), ref[c]
        a = float(a) if a is not None else np.nan
        if np.isnan(a) and np.isnan(b):
            continue
        if np.isnan(a) != np.isnan(b) or not np.isclose(a, b, rtol=1e-12, atol=1e-15):
            out.append(dict(caseid=int(ref.caseid), col=c, new=a, ref=b, n_flat_breaths=new.get('n_flat_breaths', 0)))
    return out


def compare(new: dict, ref: pd.Series):
    """Return max abs difference over numeric feature columns; asserts status and NaN pattern are identical."""
    assert new['status'] == ref['status'], (int(ref.caseid), new['status'], ref['status'])
    worst = 0.0
    for c in FEATURE_COLS:
        a, b = new.get(c, np.nan), ref[c]
        a = float(a) if a is not None else np.nan
        if np.isnan(b) or np.isnan(a):
            assert np.isnan(a) and np.isnan(b), (int(ref.caseid), c, a, b)
            continue
        assert np.isclose(a, b, rtol=1e-12, atol=1e-15), (int(ref.caseid), c, a, b)
        worst = max(worst, abs(a - b))
    return worst
