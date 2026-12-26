import json

import numpy as np

import synth
from capnospiro import assess_array
from capnospiro.cli import main


def test_assess_array_keys():
    r = assess_array(synth.capnogram(40, 12, 0.12, seed=3)[int(60 * 62.5):], age=68, sex='M', height=168, rr=12, tv=480)
    for k in ('SIIIn', 'z_SIIIn', 'SIIIn_p95', 'centile_band', 'above_normal_p95', 'z_SIIIn_ge_1645', 'status', 'warnings'):
        assert k in r
    assert r['status'] == 'ok' and r['nbreath'] >= 150


def test_cli_array_json(tmp_path, capsys):
    p = tmp_path / 'co2.npy'; np.save(p, synth.capnogram(40, 12, 0.03, seed=4))
    assert main(['array', str(p), '--age', '55', '--sex', 'F', '--height', '160', '--rr', '12', '--tv', '420', '--json']) == 0
    out = json.loads(capsys.readouterr().out)
    assert out['sex'] == 'F' and isinstance(out['above_normal_p95'], bool)


def test_out_of_range_warning():
    r = assess_array(synth.capnogram(40, 12, 0.03, seed=5), age=50, sex='F', height=160, rr=25, tv=420)
    assert any('RR' in w for w in r['warnings'])
