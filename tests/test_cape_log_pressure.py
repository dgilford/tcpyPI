"""Analytic work integrals for a dry parcel on a log-pressure grid."""

import numpy as np
import pytest
from test_cape_first_layer import _boundary_layer_parcel, _saturated_parcel

from tcpyPI import constants, utilities
from tcpyPI.pi import cape


def _dry_column(x, b, between_levels=False):
    """Prescribe density-temperature differences b at x = ln(PP/P), starting at launch."""
    TP, RP, PP = 300.0, 1e-5, 1000.0
    P = PP * np.exp(-x)
    density_factor = (1 + RP / constants.EPS) / (1 + RP)
    S = utilities.entropy_S(TP, RP, PP)
    kappa_m = (constants.RD + RP * constants.RV) / (constants.CPD + RP * constants.CPV)
    T_parcel = TP * (P / PP) ** kappa_m
    for _ in range(2):
        s_now = np.array([utilities.entropy_S(t, RP, p) for t, p in zip(T_parcel, P)])
        T_parcel += (S - s_now) * T_parcel / (constants.CPD + RP * constants.CPV)
    T = T_parcel - b / density_factor
    if between_levels:
        # Measure the environment on either side of launch. Extend the same
        # line in log pressure from x[1] through x[0] to the level below.
        P[0] = PP * np.exp(x[1])
        T[0] = 2 * T[0] - T[1]
    # A level strictly below ptop is excluded from the ascent.
    P = np.append(P, 90.0)
    T = np.append(T, T[-1])
    return TP, RP, PP, T, np.full_like(T, RP), P


@pytest.mark.parametrize("between_levels", [False, True])
@pytest.mark.parametrize("zero", [0.05, 0.1, 0.25, 0.5])
def test_integral_of_linear_buoyancy(zero, between_levels):
    # b(x) = 4 (1 - x/zero) has an analytic antiderivative. Its work peaks
    # at the zero, or at the retained top if the parcel is still buoyant.
    # Place the zero inside the first layer, on a level, aloft, or above the top.
    top = 0.4
    peak = min(zero, top)
    expected = 4 * constants.RD * (peak - peak**2 / (2 * zero))
    # Add a level inside a layer, then split at the peak. All three profiles
    # represent exactly the same buoyancy function.
    for extra in ([], [0.03], [peak]):
        x = np.unique([0.0, 0.1, 0.2, top] + extra)
        TP, RP, PP, T, R, P = _dry_column(x, 4 * (1 - x / zero), between_levels)
        work, tob, lnb, flag = cape(TP, RP, PP, T, R, P, ptop=100.0)
        assert flag == 1
        np.testing.assert_allclose(work, expected, rtol=2e-12)
        np.testing.assert_allclose(lnb, PP * np.exp(-peak), rtol=1e-13)
        expected_t = np.interp(-peak, np.log(P[-2::-1] / PP), T[-2::-1])
        np.testing.assert_allclose(tob, expected_t, rtol=1e-13)


def test_later_peak_includes_earlier_negative_work():
    # The first layer contributes -0.3 Rd, the next +0.2 Rd. From b=6 to
    # its zero, the final triangle contributes +0.225 Rd (three quarters of a layer).
    x = np.array([0.0, 0.1, 0.2, 0.3])
    args = _dry_column(x, np.array([-4.0, -2.0, 6.0, -2.0]), between_levels=True)
    work, _, lnb, flag = cape(*args, ptop=100.0)
    assert flag == 1
    np.testing.assert_allclose(work, 0.125 * constants.RD, rtol=2e-12)
    np.testing.assert_allclose(lnb, args[2] * np.exp(-0.275), rtol=1e-13)


@pytest.mark.parametrize("sounding", ["example", "black_sea"])
@pytest.mark.parametrize("parcel", [_boundary_layer_parcel, _saturated_parcel])
@pytest.mark.parametrize("PP", [1000.0, 987.5, 950.0])
def test_outflow_pressure_and_temperature_share_a_log_pressure_weight(sounding, parcel, PP):
    TP, RP, PP, T, R, P = parcel(sounding, PP)
    _, tob, lnb, flag = cape(TP, RP, PP, T, R, P)
    assert flag == 1
    expected = np.interp(np.log(lnb), np.log(P[::-1]), T[::-1])
    np.testing.assert_allclose(tob, expected, rtol=1e-13)
