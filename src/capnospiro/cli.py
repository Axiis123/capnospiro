"""Command line: ``capnospiro case 4321`` or ``capnospiro array co2.npy --age 66 --sex M --height 168 --rr 12 --tv 480``."""
from __future__ import annotations

import argparse
import json
import sys

import numpy as np

from .api import assess_array, assess_case
from .reference import DEFAULT_REFERENCE, REFERENCE_FILES, use_reference

KEYS = ['caseid', 'status', 'nbreath', 'age', 'sex', 'RR', 'TVkg', 'SIIIn', 'z_SIIIn', 'z_upstroke', 'z_alpha',
        'SIIIn_p05', 'SIIIn_p50', 'SIIIn_p95', 'centile_band', 'above_normal_p95', 'z_SIIIn_ge_1645']


def _clean(o):
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def _print(r: dict, as_json: bool):
    if as_json:
        print(json.dumps(_clean(r), indent=1)); return
    for k in KEYS:
        if k in r:
            v = r[k]
            print(f'{k:>18}: {v:.4g}' if isinstance(v, (float, np.floating)) else f'{k:>18}: {v}')
    flag = r.get('above_normal_p95')
    print('\n' + ('FLAG: phase-III slope above the NDA 95th centile for age and sex -> consider spirometry.'
                  if flag else 'No flag: phase-III slope not above the NDA 95th centile for age and sex.'))
    for w in r.get('warnings', []):
        print('warning:', w)
    print(r['disclaimer'])


def main(argv=None):
    ap = argparse.ArgumentParser(prog='capnospiro', description=__doc__)
    sub = ap.add_subparsers(dest='cmd', required=True)
    c = sub.add_parser('case', help='assess a VitalDB case by caseid (downloads it)')
    c.add_argument('caseid', type=int)
    a = sub.add_parser('array', help='assess a CO2 waveform (.npy/.txt/.csv, one value per sample, mmHg)')
    a.add_argument('path')
    a.add_argument('--age', type=float, required=True)
    a.add_argument('--sex', required=True, choices=['M', 'F', 'm', 'f'])
    a.add_argument('--height', type=float, required=True, help='cm')
    a.add_argument('--rr', type=float, required=True, help='ventilator rate, /min')
    a.add_argument('--tv', type=float, required=True, help='tidal volume, mL')
    a.add_argument('--fs', type=float, default=62.5, help='sampling rate, Hz (VitalDB data: 62.5)')
    for p in (c, a):
        p.add_argument('--json', action='store_true', help='full JSON output')
        p.add_argument('--reference', default=DEFAULT_REFERENCE, choices=sorted(REFERENCE_FILES),
                       help='equation set (default 1.1 = adults only; 1.0 = earlier set incl. paediatric cases)')
    args = ap.parse_args(argv)
    use_reference(args.reference)
    if args.cmd == 'case':
        r = assess_case(args.caseid)
    else:
        co2 = np.load(args.path) if args.path.endswith('.npy') else np.loadtxt(args.path, delimiter=',' if args.path.endswith('.csv') else None)
        r = assess_array(np.ravel(co2), args.age, args.sex, args.height, args.rr, args.tv, fs=args.fs)
    _print(r, args.json)
    return 0


if __name__ == '__main__':
    sys.exit(main())
