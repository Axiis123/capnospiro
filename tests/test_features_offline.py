"""Offline: the refactored package reproduces the frozen features_F_v11.py exactly on synthetic recordings,
through the same VitalDB code path (vitaldb.VitalFile replaced by a fake)."""
import hashlib
import importlib.util
import sys
import types
from pathlib import Path

import numpy as np
import pytest

import synth
from capnospiro import breath_features
from capnospiro.features import case_status, pip_change

FROZEN = Path(__file__).parent / 'frozen' / 'features_F_v11.py'
FROZEN_SHA = 'a6d2c68591d4e53d1bd8d34e7b5a8e3e6de68ff8fd68cd11ef4844bd73b46dc8'


@pytest.fixture(scope='module')
def fake_env(monkeypatch_module):
    fake = types.ModuleType('vitaldb'); fake.VitalFile = synth.FakeVitalFile
    monkeypatch_module.setitem(sys.modules, 'vitaldb', fake)
    spec = importlib.util.spec_from_file_location('features_F_v11_frozen', FROZEN)
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    from capnospiro import vitaldb_io
    return mod, vitaldb_io


@pytest.fixture(scope='module')
def monkeypatch_module():
    mp = pytest.MonkeyPatch(); yield mp; mp.undo()


def test_frozen_copy_is_the_hashed_file():
    assert hashlib.sha256(FROZEN.read_bytes()).hexdigest() == FROZEN_SHA


CASES = [  # caseid, minutes, rr, slope, pip drift, anestart, opstart
    (1, 70, 12, 0.03, 0.0, -600, 2400),     # shallow slope, anestart<0 -> window clipped to 0 (A1)
    (2, 70, 14, 0.12, 0.0, 300, 4000),      # steep slope
    (3, 70, 10, 0.06, 0.6, 0, 3600),        # PIP change > 30%
    (4, 30, 12, 0.05, 0.0, 0, 1300),        # short window -> < 150 breaths
    (5, 70, 16, -0.01, 0.0, 120, 5000),     # negative slope
    (6, 70, 12, 0.06, 0.0, -5000, -1500),   # window entirely before recording -> no_window
]


@pytest.mark.parametrize('caseid,minutes,rr,slope,drift,anestart,opstart', CASES)
def test_package_equals_frozen_v11(fake_env, caseid, minutes, rr, slope, drift, anestart, opstart):
    frozen, vio = fake_env
    synth.FakeVitalFile.registry[caseid] = dict(co2=synth.capnogram(minutes, rr, slope, seed=caseid),
                                                num=synth.numerics(minutes * 60, drift=drift, seed=caseid))
    ref, tpl_ref = frozen.case_features(caseid, anestart, opstart)
    new = vio.extract_case(caseid, anestart, opstart, return_templates=True)
    assert new['status'] == ref['status']
    for k, v in ref.items():
        if k in ('caseid', 'status', 'n_flat_breaths'):
            continue
        a = new[k]
        assert (np.isnan(a) and np.isnan(v)) or a == v, (k, a, v)    # bit-identical
    if tpl_ref is not None:
        assert np.array_equal(new['template'], tpl_ref)


def test_slope_direction():
    lo = breath_features(synth.capnogram(30, 12, 0.02, seed=1))['SIIIn']
    hi = breath_features(synth.capnogram(30, 12, 0.15, seed=1))['SIIIn']
    assert hi > lo > 0


def test_case_status_rules():
    assert case_status(149, 0.0) == 'lt150_breaths'
    assert case_status(150, None) == 'ok'
    assert case_status(200, 0.31) == 'pip_change_gt30'
    assert case_status(200, 0.30) == 'ok'
    assert case_status(200, np.nan) == 'no_pip'


def test_pip_change_starts_at_first_recorded_value():
    pip = np.r_[np.full(100, np.nan), np.full(300, 20.0), np.full(300, 26.0)]
    f, l, ch = pip_change(pip)
    assert (f, l) == (20.0, 26.0) and ch == pytest.approx(0.3)
