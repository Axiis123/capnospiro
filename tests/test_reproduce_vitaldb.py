"""Network: re-extract VitalDB cases with capnospiro and compare with the published feature file.

* test_50_random_usable: 50 usable cases drawn with default_rng(2027), via the public caseid API (assess_case);
  features vs full_cohort_features.csv, z (equation set v1.1) vs the A3 file.
* test_whole_file (slow; CAPNOSPIRO_FULL=1): all 5,836 cases, 10 threads.
"""
import os
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest

from capnospiro import assess_case
from capnospiro.vitaldb_io import extract_case
import json

import pandas as pd

from conftest import compare, diffs


@pytest.mark.network
def test_50_random_usable(cohort, cohort_a3):
    U = cohort[cohort.usable_primary]
    ids = np.random.default_rng(2027).choice(sorted(U.caseid), 50, replace=False)
    ref = cohort.set_index('caseid'); ref_a3 = cohort_a3.set_index('caseid')
    with ThreadPoolExecutor(8) as ex:
        res = list(ex.map(assess_case, [int(i) for i in ids]))
    worst = 0.0
    for r in res:
        row = ref.loc[r['caseid']]; row['caseid'] = r['caseid']
        worst = max(worst, compare(r, row))
        # z of cases outside the NDA group use the all-NDA equation: v1.1 (default) vs the A3 file
        if r['caseid'] in ref_a3.index and ref_a3.loc[r['caseid'], 'fold'] < 0:
            assert np.isclose(r['z_SIIIn'], ref_a3.loc[r['caseid'], 'z_SIIIn'], rtol=0, atol=1e-10, equal_nan=True)
    print('max abs diff over 50 cases:', worst)


@pytest.mark.network
@pytest.mark.slow
def test_whole_file(cohort):
    rows = list(cohort.itertuples())
    def work(r):
        for _ in range(3):
            try:
                return extract_case(r.caseid, r.anestart, r.opstart)
            except Exception:
                pass
        return dict(caseid=r.caseid, status='error')
    with ThreadPoolExecutor(int(os.environ.get('CAPNOSPIRO_THREADS', 10))) as ex:
        res = list(ex.map(work, rows))
    ref = cohort.set_index('caseid', drop=False)
    D = pd.DataFrame([d for r in res for d in diffs(r, ref.loc[r['caseid']])])
    nflat = {int(r['caseid']): r.get('n_flat_breaths', 0) for r in res}
    rep = dict(n_cases=len(res), n_cases_with_any_difference=int(D.caseid.nunique()) if len(D) else 0,
               n_cases_with_flat_breath=int(sum(v > 0 for v in nflat.values())),
               differences=D.to_dict('records') if len(D) else [])
    path = os.environ.get('CAPNOSPIRO_REPORT')
    if path:
        json.dump(rep, open(path, 'w'), indent=1, default=float)
    print(json.dumps({k: v for k, v in rep.items() if k != 'differences'}))
    if len(D):
        print(D.to_string())
    # Only allowed disagreement: alpha in cases with a flat-phase-III breath (BLAS-dependent sign of a ~1e-14 slope),
    # and then only by a fraction of a rank (relative difference < 1%). Everything else must be identical.
    bad = D[~((D.col == 'alpha') & (D.n_flat_breaths > 0) & (np.abs(D.new - D.ref) / np.abs(D.ref) < 0.01))] if len(D) else D
    assert len(bad) == 0, bad.to_string()
