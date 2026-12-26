"""Offline, whole file: z-scores and centile flags reproduce the published feature files.

* equation set v1.1 (default; adults, amendment A3) against full_cohort_features_A3.csv
* equation set v1.0 (selectable) against full_cohort_features.csv

NDA = no documented abnormality, the group coded 'Normal' in the files.
"""
import numpy as np
import pytest

from capnospiro.reference import (DEFAULT_REFERENCE, active_reference, centiles, covariates, reference_set,
                                  range_warnings, use_reference, zscores)

MODP = ('Moderate', 'MixSev')


def _z_all(df):
    Z = {f: [] for f in ('z_SIIIn', 'z_upstroke', 'z_alpha')}
    for r in df.itertuples():
        cov = covariates(r.age, r.sex, r.height, r.RR, r.TV); cov.pop('pbw')
        z = zscores(dict(SIIIn=r.SIIIn, upstroke=r.upstroke, alpha=r.alpha), cov)
        for k in Z:
            Z[k].append(z[k])
    return {k: np.array(v) for k, v in Z.items()}


def _check_z(df, max_median, max_p99):
    """Rows scored with the all-NDA equation (everything except the cross-fitted NDA cases, fold >= 0) must
    match to float precision; those NDA cases differ only by cross-fitting."""
    Z = _z_all(df)
    cf = (df.fold >= 0).values
    out = {}
    for k, v in Z.items():
        ref = df[k].values
        both = np.isfinite(ref) & np.isfinite(v)
        assert (np.isfinite(ref) == np.isfinite(v)).all(), k
        assert np.allclose(v[~cf & both], ref[~cf & both], rtol=0, atol=1e-10), k
        d = np.abs(v - ref)[cf & both]
        out[k] = (float(np.median(d)), float(np.percentile(d, 99)), float(d.max()))
        assert np.median(d) < max_median and np.percentile(d, 99) < max_p99, (k, out[k])
    return out


def _pct_flagged(df):
    U = df[df.usable_primary]
    flag = np.array([centiles(r.SIIIn, r.age, r.sex)['above_normal_p95'] for r in U.itertuples()])
    g = U.grp.values
    return {n: round(100 * flag[m].mean(), 1) for n, m in
            [('Normal', g == 'Normal'), ('Mild', g == 'Mild'), ('Moderate+', np.isin(g, MODP)), ('Restrictive', g == 'Restrictive')]}


# ------------------------------------------------------------------ v1.1 (default, adults)
def test_default_is_v11():
    assert DEFAULT_REFERENCE == '1.1' and active_reference() == '1.1'
    R = reference_set()
    assert R['version'] == '1.1'
    assert R['reference_equations']['SIIIn']['n'] == 3560
    assert R['centiles']['men']['n'] + R['centiles']['women']['n'] == 3562


def test_tvkg_matches_file(cohort_a3):
    d = cohort_a3.dropna(subset=['height', 'TV'])
    tvkg = np.array([covariates(r.age, r.sex, r.height, r.RR, r.TV)['TVkg'] for r in d.itertuples()])
    assert np.allclose(tvkg, d.TVkg.values, rtol=1e-13, atol=0)


def test_a3_file_is_adults_only(cohort_a3):
    assert cohort_a3.age.min() >= 18 and len(cohort_a3) == 5783
    U = cohort_a3[cohort_a3.usable_primary & ~cohort_a3.is_dev]
    assert U.grp.value_counts().to_dict() == {'Normal': 3562, 'Mild': 336, 'Restrictive': 224, 'MixSev': 61, 'Moderate': 59}
    assert (U.pbw > 0).all()


def test_z_whole_file_v11(cohort_a3):
    # adult equation set: cross-fitted NDA z stay close to the all-NDA z (measured: median 0.024, max 0.29 SD;
    # v1.0 had differences up to 31 SD from PBW <= 0 infants)
    out = _check_z(cohort_a3, max_median=0.05, max_p99=0.2)
    assert max(v[2] for v in out.values()) < 0.5, out


def test_centile_flags_v11(cohort_a3):
    assert _pct_flagged(cohort_a3) == {'Normal': 5.1, 'Mild': 10.1, 'Moderate+': 32.5, 'Restrictive': 5.8}


def test_z_rule_v11(cohort_a3):
    U = cohort_a3[cohort_a3.usable_primary & cohort_a3.z_SIIIn.notna()]
    f = U.z_SIIIn.values >= 1.645
    assert round(100 * f[U.grp.values == 'Normal'].mean(), 1) == 11.0
    assert round(100 * f[np.isin(U.grp.values, MODP)].mean(), 1) == 50.8


def test_v11_tvkg_coefficient_stable():
    # amendment A3's motivation: the TV/kg coefficient of the SIIIn equation was unstable across folds in v1.0
    assert 0.003 < reference_set('1.1')['reference_equations']['SIIIn']['coef']['TVkg'] < 0.005
    assert reference_set('1.0')['reference_equations']['SIIIn']['coef']['TVkg'] < 0.001


# ------------------------------------------------------------------ v1.0 (selectable, for reproduction)
def test_use_reference_switches_and_validates():
    use_reference('1.0'); assert reference_set()['reference_equations']['SIIIn']['n'] == 3599
    use_reference('1.1'); assert reference_set()['reference_equations']['SIIIn']['n'] == 3560
    with pytest.raises(ValueError):
        use_reference('2.0')


def test_z_whole_file_v10(cohort, ref_v10):
    # v1.0 was fitted with paediatric NDA cases; restrict the cross-fitted comparison to adults with PBW > 0
    adult = cohort[~((cohort.fold >= 0) & ((cohort.age < 18) | (cohort.pbw <= 0)))]
    _check_z(adult, max_median=0.05, max_p99=0.5)


def test_centile_flags_v10(cohort, ref_v10):
    assert _pct_flagged(cohort) == {'Normal': 5.1, 'Mild': 9.5, 'Moderate+': 33.3, 'Restrictive': 4.4}


def test_z_rule_v10(cohort):
    U = cohort[cohort.usable_primary & cohort.z_SIIIn.notna()]
    f = U.z_SIIIn.values >= 1.645
    assert round(100 * f[U.grp.values == 'Normal'].mean(), 1) == 9.9
    assert round(100 * f[np.isin(U.grp.values, MODP)].mean(), 1) == 50.0


def test_reference_set_metadata_v10():
    R = reference_set('1.0')
    assert R['reference_equations']['SIIIn']['n'] == 3599
    assert R['centiles']['men']['n'] + R['centiles']['women']['n'] == 3601
    assert round(R['reference_equations']['SIIIn']['coef']['age'], 7) == 0.0004489
    assert round(R['reference_equations']['SIIIn']['sd_ref'], 6) == 0.018406


# ------------------------------------------------------------------ both
def test_paediatric_warning():
    cov = covariates(6, 'M', 97, 20, 100)
    assert cov['pbw'] <= 0 and any('adults' in w for w in range_warnings(cov))


@pytest.mark.parametrize('version', ['1.1', '1.0'])
def test_centile_lines_ordered(version):
    old = active_reference(); use_reference(version)
    try:
        for sex in ('M', 'F'):
            for age in range(20, 91, 5):
                c = centiles(0.05, age, sex)
                assert c['SIIIn_p05'] < c['SIIIn_p50'] < c['SIIIn_p95']
    finally:
        use_reference(old)
