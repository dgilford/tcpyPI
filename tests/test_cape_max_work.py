"""Tests for CAPE as the maximum buoyancy work in ``cape()`` (GitHub issue #77).

pcmin.m (and tcpyPI through v1.5.0) integrates to the highest buoyant level, so
a marginal level aloft that becomes buoyant pulls all of the negative area
beneath it into CAPE at once.
"""

import numpy as np
import pytest

from tcpyPI import constants, utilities
from tcpyPI.pi import cape

from test_marginal_convergence import era5_sounding


def _boundary_layer_parcel(PP=975.0):
    """Boundary-layer parcel of the PI iteration on a sounding with two buoyant layers.

    The parcel is buoyant up to 740 hPa and negatively buoyant from there to the
    upper troposphere, where it is marginally stable near 350 hPa.
    """
    SSTC, MSL, P, TC, R = era5_sounding("south_atlantic_2016")
    T = utilities.T_Ctok(TC)
    R = R * 0.001
    RP = constants.EPS * R[0] * MSL / (PP * (constants.EPS + R[0]) - R[0] * MSL)
    return T[0], RP, PP, T, R, P


def _cool_level(T, P, level, cooling):
    T = T.copy()
    T[P == level] -= cooling
    return T


def test_cape_never_decreases_when_environment_cools():
    # Cooling the environment at one level makes the parcel more buoyant there,
    # so it can only add buoyancy work. Under v1.5.0, cooling the 350 hPa level
    # by 2.49 K makes it the highest buoyant level and CAPE drops from 113.9
    # J/kg to zero.
    TP, RP, PP, T, R, P = _boundary_layer_parcel()
    coolings = np.linspace(0.0, 20.0, 401)
    out = [cape(TP, RP, PP, _cool_level(T, P, 350.0, c), R, P) for c in coolings]
    CAPED = np.array([o[0] for o in out])
    LNB = np.array([o[2] for o in out])

    steps = np.diff(CAPED)
    assert steps.min() >= 0.0
    # continuous: one level contributes at most RD*dT*(sum of its two layer weights)
    assert steps.max() < 5.0

    # the lower buoyant layer keeps its work and its LNB while it is the maximum
    np.testing.assert_allclose(CAPED[0], 113.93927804514774, rtol=1e-12)
    np.testing.assert_allclose(LNB[0], 739.9193275959369, rtol=1e-12)
    assert CAPED[coolings <= 12.0].max() == CAPED[0]
    # and the LNB moves aloft only once the upper layer has more work
    assert CAPED[-1] > CAPED[0]
    assert LNB[-1] < 350.0


@pytest.mark.parametrize("ptop", [100, 200, 300, 400, 500, 600, 700])
def test_cape_never_decreases_when_more_levels_are_retained(ptop):
    # Under v1.5.0 this parcel has 113.9 J/kg in the sounding cut off at 400 hPa
    # and zero CAPE in the full sounding.
    TP, RP, PP, T, R, P = _boundary_layer_parcel()
    T = _cool_level(T, P, 350.0, 3.0)
    full = cape(TP, RP, PP, T, R, P, ptop=50)
    cut = cape(TP, RP, PP, T, R, P, ptop=ptop)
    assert full[3] == 1
    assert full[0] >= cut[0] > 0


def test_no_positive_work_flags_no_lnb():
    # Warm the lower troposphere so that the only buoyant level is a marginal
    # one near 350 hPa, reached through a deep layer of negative buoyancy. No
    # candidate has positive work: zero CAPE and no level of neutral buoyancy.
    # v1.5.0 clamps the negative area to zero CAPE but still reports the LNB
    # above 350 hPa with IFLAG=1.
    TP, RP, PP, T, R, P = _boundary_layer_parcel()
    T = _cool_level(T, P, 350.0, 3.0)
    T[(P <= PP) & (P >= 400.0)] += 15.0
    CAPED, TOB, LNB, IFLAG = cape(TP, RP, PP, T, R, P)
    assert CAPED == 0 and IFLAG == 4
    assert np.isnan(TOB) and np.isnan(LNB)
