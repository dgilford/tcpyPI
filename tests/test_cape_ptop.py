"""Tests for inclusive ``ptop`` level retention (``P >= ptop``) in ``cape()`` (issue #98)."""

import numpy as np
import pytest
from test_cape_jmin import _profile_si
from test_outflow_source import _example_profile

import tcpyPI
from tcpyPI import utilities
from tcpyPI.pi import cape


def test_level_at_ptop_is_retained_and_levels_below_ptop_are_ignored():
    # Cool 70 hPa on the docstring sounding so the saturated parcel crosses
    # neutral buoyancy inside the 70 -> 50 hPa layer, then append stratospheric
    # levels below ptop = 50 hPa.
    SSTC, _, P, T, R = _profile_si()
    T = T.copy()
    T[P == 100.0] = utilities.T_Ctok(-82.0)
    T[P == 70.0] = utilities.T_Ctok(-95.0)
    T[P == 50.0] = utilities.T_Ctok(-60.0)

    P_ext = np.append(P, [30.0, 10.0])
    T_ext = np.append(T, [utilities.T_Ctok(-50.0), utilities.T_Ctok(-40.0)])
    R_ext = np.append(R, [R[-1], R[-1]])

    TP = utilities.T_Ctok(SSTC)
    PP = 950.0
    RP = utilities.rv(utilities.es_cc(SSTC), PP)

    at_50 = cape(TP, RP, PP, T_ext, R_ext, P_ext, ptop=50.0)
    at_49 = cape(TP, RP, PP, T, R, P, ptop=49.0)
    above_50 = cape(TP, RP, PP, T_ext, R_ext, P_ext, ptop=50.1)
    assert at_50[3] == 1
    assert 50.0 < at_50[2] < 70.0
    assert at_50[0] > above_50[0]
    np.testing.assert_array_equal(at_50, at_49)

    # Perturbing levels strictly below ptop must not change any output.
    T_pert = T_ext.copy()
    R_pert = R_ext.copy()
    T_pert[P_ext < 50.0] -= 40.0
    R_pert[P_ext < 50.0] *= 10.0
    np.testing.assert_array_equal(at_50, cape(TP, RP, PP, T_pert, R_pert, P_ext, ptop=50.0))


def test_sounding_ending_above_ptop_retains_its_top_level():
    # On the docstring example, the saturated outflow lies at ~83.76 hPa, inside
    # the 100 -> 70 hPa layer. A sounding that ends at 70 hPa (with default
    # ptop = 50 hPa) must retain 70 hPa rather than dropping argmin(|P - 50|).
    SSTC, MSL, P, TC, R = _example_profile()
    full = tcpyPI.pi(SSTC, MSL, P, TC, R, ptop=50.0)
    truncated_at_70 = tcpyPI.pi(SSTC, MSL, P[:-1], TC[:-1], R[:-1], ptop=50.0)
    assert full[2] == truncated_at_70[2] == 1
    assert 70.0 < full[4] < 100.0
    np.testing.assert_array_equal(truncated_at_70, full)


@pytest.mark.parametrize("upper_below_ptop", [39.0, 40.0, 41.0])
def test_symmetric_tie_around_ptop_retains_upper_valid_level(upper_below_ptop):
    # With ptop = 50 hPa and levels at 60 hPa and {39, 40, 41} hPa, 60 hPa is
    # always >= ptop and must be retained regardless of how close the next level
    # sits below ptop.
    SSTC, _, P, T, R = _profile_si()
    P_tie = np.append(P[:-1], [60.0, upper_below_ptop])
    T_tie = np.append(T[:-1], [utilities.T_Ctok(-75.0), utilities.T_Ctok(-60.0)])
    R_tie = np.append(R[:-1], [R[-1], R[-1]])

    TP = utilities.T_Ctok(SSTC)
    RP = utilities.rv(utilities.es_cc(SSTC), 950.0)
    expected = cape(TP, RP, 950.0, T_tie[:-1], R_tie[:-1], P_tie[:-1], ptop=50.0)
    actual = cape(TP, RP, 950.0, T_tie, R_tie, P_tie, ptop=50.0)
    np.testing.assert_array_equal(actual, expected)


def test_cape_is_non_decreasing_as_ptop_decreases():
    SSTC, _, P, T, R = _profile_si()
    T_cold = T.copy()
    T_cold[P <= 100.0] = utilities.T_Ctok(-90.0)
    P_ext = np.append(P, [30.0, 20.0])
    T_ext = np.append(T_cold, [utilities.T_Ctok(-90.0), utilities.T_Ctok(-90.0)])
    R_ext = np.append(R, [R[-1], R[-1]])

    TP = utilities.T_Ctok(SSTC)
    RP = utilities.rv(utilities.es_cc(SSTC), 950.0)
    ptops = [200.0, 100.0, 70.1, 70.0, 50.1, 50.0, 30.1, 30.0, 20.0]
    works = [cape(TP, RP, 950.0, T_ext, R_ext, P_ext, ptop=pt)[0] for pt in ptops]
    assert np.all(np.diff(works) >= 0.0)
    assert works[-1] > works[0] > 0.0
