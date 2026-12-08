"""Tests for the layer between the parcel and the first level above it in ``cape()``.

``cape()`` integrates this layer from the buoyancy of the parcel at its own
pressure PP, with the environment interpolated linearly in log pressure, so CAPE is
continuous as PP crosses a sounding level.
"""

import numpy as np
import pytest

from tcpyPI import constants, utilities
from tcpyPI.pi import cape

from test_cape_jmin import _profile_si
from test_marginal_convergence import era5_sounding
from test_outflow_source import _example_profile, _no_env_lnb_profile, _shallow_env_lnb_profile


def _soundings():
    """Soundings as ``(SSTC, MSL, P, T, R)`` in ``cape()`` units (K and g/g)."""
    out = {
        "example": _example_profile(),
        "arabian_sea": _no_env_lnb_profile(),
        "black_sea": _shallow_env_lnb_profile(),
        "lake_victoria_2020": era5_sounding("lake_victoria_2020"),
    }
    return {
        name: (SSTC, MSL, np.asarray(P, dtype=float), utilities.T_Ctok(TC), R * 0.001)
        for name, (SSTC, MSL, P, TC, R) in out.items()
    }


SOUNDINGS = _soundings()
# sounding levels that the parcel pressure crosses during the PI iteration
LEVELS = [975.0, 950.0, 925.0, 900.0, 875.0, 850.0]


def _boundary_layer_parcel(sounding, PP):
    # the CAPEM parcel of pi(): lowest-level air, moistened as its pressure drops
    SSTC, MSL, P, T, R = SOUNDINGS[sounding]
    RP = constants.EPS * R[0] * MSL / (PP * (constants.EPS + R[0]) - R[0] * MSL)
    return T[0], RP, PP, T, R, P


def _saturated_parcel(sounding, PP):
    # the CAPE* parcel of pi(): saturated at the sea surface temperature
    SSTC, MSL, P, T, R = SOUNDINGS[sounding]
    return utilities.T_Ctok(SSTC), utilities.rv(utilities.es_cc(SSTC), PP), PP, T, R, P


@pytest.mark.parametrize("sounding", sorted(SOUNDINGS))
@pytest.mark.parametrize("level", LEVELS)
def test_boundary_layer_cape_is_continuous_across_levels(sounding, level):
    # a continuous CAPE changes in proportion to the step (roughly 50 J/kg per hPa)
    at = cape(*_boundary_layer_parcel(sounding, level))
    for eps in (1e-2, 1e-4, 1e-6):
        below = cape(*_boundary_layer_parcel(sounding, level + eps))
        above = cape(*_boundary_layer_parcel(sounding, level - eps))
        assert below[3] == at[3] == above[3]
        assert abs(below[0] - above[0]) < 300.0 * eps
        assert abs(below[0] - at[0]) < 300.0 * eps
        assert abs(above[0] - at[0]) < 300.0 * eps


@pytest.mark.parametrize("sounding", sorted(SOUNDINGS))
@pytest.mark.parametrize("level", LEVELS)
def test_saturated_cape_is_continuous_across_levels(sounding, level):
    # the iterative entropy inversion that lifts the saturated parcel leaves a
    # small noise floor, which does not shrink with the step in PP
    at = cape(*_saturated_parcel(sounding, level))
    for eps in (1e-2, 1e-4, 1e-6):
        below = cape(*_saturated_parcel(sounding, level + eps))
        above = cape(*_saturated_parcel(sounding, level - eps))
        assert below[3] == at[3] == above[3] == 1
        assert abs(below[0] - above[0]) < 300.0 * eps + 0.02
        assert abs(below[0] - at[0]) < 300.0 * eps + 0.02
        assert abs(above[0] - at[0]) < 300.0 * eps + 0.02


@pytest.mark.parametrize(
    "parcel, PP, expected",
    [
        # (CAPED, TOB, LNB) with zero launch-layer depth
        (_saturated_parcel, 1000.0, (6243.489444293281, 195.36176459815547, 93.04989372587114)),
        (_saturated_parcel, 975.0, (7469.805782480417, 195.97261290246283, 89.73164197323841)),
        (_saturated_parcel, 950.0, (8713.216480631863, 196.6021399326175, 86.43569327895382)),
        (_saturated_parcel, 925.0, (9980.192262042974, 197.2517394055032, 83.1615192004273)),
        (_boundary_layer_parcel, 1000.0, (73.73143067590331, 277.4149384050494, 587.343649075546)),
        # two buoyant layers: the lower one has more work (v1.5.0: 267.33 J/kg, LNB at 213 hPa)
        (_boundary_layer_parcel, 975.0, (308.9869141336357, 269.6223554304841, 480.28022878775135)),
        (_boundary_layer_parcel, 950.0, (1205.8826664282635, 202.13004811749212, 130.7699168691978)),
        (_boundary_layer_parcel, 925.0, (2273.8973304130955, 198.27873072135756, 116.59660131527268)),
    ],
)
def test_parcel_on_a_level(parcel, PP, expected):
    # the layer between the parcel and JMIN has no depth
    out = cape(*parcel("example", PP))
    assert out[3] == 1
    np.testing.assert_allclose(out[:3], expected, rtol=1e-12)


def _synthetic(warm_parcel_by, warm_above_by):
    """Docstring sounding, warmed by ``warm_above_by`` from 975 hPa up, and a parcel
    of lowest-level air warmed by ``warm_parcel_by``."""
    _, _, P, T, R = _profile_si()
    T = T.copy()
    T[P <= 975.0] += warm_above_by
    return T[0] + warm_parcel_by, R[0], T, R, P


@pytest.mark.parametrize("level", [975.0, 950.0, 925.0])
@pytest.mark.parametrize(
    "warm_parcel_by, warm_above_by",
    [
        (2.0, 0.0),  # buoyant at PP and at JMIN
        (2.0, 15.0),  # buoyant at PP, not at JMIN
        (-4.0, -8.0),  # not buoyant at PP, buoyant at JMIN
        (-4.0, 15.0),  # not buoyant at PP or at JMIN
    ],
)
def test_cape_is_continuous_for_every_sign_of_buoyancy(level, warm_parcel_by, warm_above_by):
    TP, RP, T, R, P = _synthetic(warm_parcel_by, warm_above_by)
    at = cape(TP, RP, level, T, R, P)
    for eps in (1e-2, 1e-4, 1e-6):
        below = cape(TP, RP, level + eps, T, R, P)
        above = cape(TP, RP, level - eps, T, R, P)
        assert below[3] == at[3] == above[3]
        assert abs(below[0] - above[0]) < 300.0 * eps
        assert abs(below[0] - at[0]) < 300.0 * eps


def test_lnb_between_parcel_and_first_level():
    # The parcel is 2 K warmer than the environment at 1000 hPa, and the
    # environment is 15 K warmer from 975 hPa up: the parcel loses its buoyancy
    # between its own pressure and the first level above it.
    TP, RP, T, R, P = _synthetic(2.0, 15.0)
    for PP in (999.5, 998.0, 997.0):
        CAPED, TOB, LNB, IFLAG = cape(TP, RP, PP, T, R, P)
        assert IFLAG == 1
        assert CAPED > 0
        assert P[1] < LNB < PP
        # the temperature is interpolated between the two levels around the parcel
        np.testing.assert_allclose(TOB, np.interp(np.log(LNB), np.log(P[1::-1]), T[1::-1]), rtol=1e-12)


def test_cape_vanishes_continuously_with_buoyancy_at_parcel():
    # as the parcel's buoyancy at its own pressure goes to zero, so does its CAPE
    _, _, T, R, P = _synthetic(0.0, 15.0)
    PP, RP = 990.0, R[0]
    # environmental density temperature at PP, interpolated linearly in log pressure
    TV0 = utilities.Trho(T[0], R[0], R[0])
    TV1 = utilities.Trho(T[1], R[1], R[1])
    TV_PP = TV1 + np.log(PP / P[1]) / np.log(P[0] / P[1]) * (TV0 - TV1)

    capes = []
    for buoyancy in (1.0, 0.1, 0.01, 0.001):
        # parcel temperature whose density temperature is TV_PP + buoyancy
        TP = (TV_PP + buoyancy) * (1.0 + RP) / (1.0 + RP / constants.EPS)
        CAPED, TOB, LNB, IFLAG = cape(TP, RP, PP, T, R, P)
        assert IFLAG == 1
        assert P[1] < LNB < PP
        capes.append(CAPED)
    assert all(a > b > 0 for a, b in zip(capes, capes[1:]))
    assert capes[-1] < 1e-6


def test_environment_is_held_constant_below_the_lowest_level():
    # A parcel below the lowest level has no level beneath it to interpolate
    # from. Holding the environment constant there is the same as adding a
    # level at the parcel pressure with the lowest level's temperature and
    # mixing ratio.
    _, _, P, T, R = _profile_si()
    lowest = 2  # drop 1000 and 975 hPa, as miss_handle=0 does for missing levels
    P, T, R = P[lowest:], T[lowest:], R[lowest:]
    TP, RP, PP = T[0], R[0] * 1.2, 970.0

    held = cape(TP, RP, PP, T, R, P)
    added = cape(TP, RP, PP, np.insert(T, 0, T[0]), np.insert(R, 0, R[0]), np.insert(P, 0, PP))
    assert held[3] == added[3] == 1
    np.testing.assert_allclose(held[:3], added[:3], rtol=1e-12)
