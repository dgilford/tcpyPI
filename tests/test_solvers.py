"""Unit tests for safeguarded parcel-temperature Newton solvers and Chandrupatla step."""

from __future__ import annotations

import math

import numpy as np
import pytest
from scipy.optimize import brentq

from tcpyPI.constants import EMANUEL_THERMO, PHYSICAL_THERMO
from tcpyPI.solvers import (
    chandrupatla_next_t,
    solve_saturated_temperature,
    solve_unsaturated_temperature,
)
from tcpyPI.thermodynamics import (
    boiling_temperature,
    dewpoint_temperature,
    saturated_entropy_and_derivative,
    total_entropy,
    vapor_pressure,
)


@pytest.mark.parametrize("thermo", [EMANUEL_THERMO, PHYSICAL_THERMO])
@pytest.mark.parametrize("p", [105_000.0, 85_000.0, 40_000.0, 10_000.0, 5_000.0])
@pytest.mark.parametrize("r_total", [0.0, 0.004, 0.018, 0.035])
def test_solve_saturated_temperature_round_trip_and_boiling_safeguard(thermo, p, r_total):
    t_boil = boiling_temperature(p, thermo)
    # Include temperatures very close to T_boil and cold upper-tropospheric temperatures.
    targets = [160.0, 210.0, 265.0, min(315.0, t_boil - 0.05), t_boil - 1e-3]
    for t_true in targets:
        if t_true <= 55.0 or t_true >= t_boil:
            continue
        s_target, _, r_true = saturated_entropy_and_derivative(t_true, p, r_total, thermo)
        # Deliberately pass bad initial guesses (near boiling or cold) to exercise safeguard.
        for bad_guess in (120.0, t_boil + 25.0, 0.5 * (50.0 + t_boil)):
            t_sol, r_sol, ok = solve_saturated_temperature(s_target, p, r_total, bad_guess, thermo)
            assert ok
            assert math.isclose(t_sol, t_true, rel_tol=1e-12)
            assert math.isclose(r_sol, r_true, rel_tol=1e-11, abs_tol=1e-15)


@pytest.mark.parametrize("p", [100_000.0, 75_000.0, 50_000.0])
@pytest.mark.parametrize("r_vapor", [1e-4, 0.010, 0.022])
def test_solve_unsaturated_temperature_matches_brentq_to_machine_precision(p, r_vapor):
    ev = vapor_pressure(r_vapor, p)
    t_sat = dewpoint_temperature(ev)
    log_er = math.log(ev / EMANUEL_THERMO.es0)

    for delta_t in (0.0, 1e-6, 0.5, 12.0, 40.0):
        t_true = t_sat + delta_t
        s_target = total_entropy(t_true, r_vapor, p)
        t_sol, ok = solve_unsaturated_temperature(
            s_target, p, ev, r_vapor, log_er, t_sat, t_sat + 5.0
        )
        assert ok
        assert math.isclose(t_sol, t_true, rel_tol=1e-13)


def test_chandrupatla_converges_superlinearly_on_nonlinear_roots():
    # Test Chandrupatla loop on both smooth and curved test functions against brentq.
    funcs = [
        (lambda x: math.exp(-0.0005 * x) * 1200.0 - x, 400.0, 1010.0),
        (lambda x: (x - 942.123456789) + 0.002 * (x - 942.123456789) ** 3, 700.0, 1020.0),
    ]
    for fn, a0, b0 in funcs:
        ref = brentq(fn, a0, b0, xtol=1e-13, rtol=1e-14)
        x1, f1 = a0, fn(a0)
        x2, f2 = b0, fn(b0)
        x3, f3 = b0, f2
        evals = 2
        tol = 1e-10
        for _ in range(40):
            width = abs(x2 - x1)
            if width <= tol or f1 == 0.0:
                break
            t = 0.5 if x3 == x2 else chandrupatla_next_t(x1, f1, x2, f2, x3, f3)
            t_lim = min(0.25, 0.5 * tol / width)
            t = min(max(t, t_lim), 1.0 - t_lim)
            xt = x1 + t * (x2 - x1)
            ft = fn(xt)
            evals += 1
            if (ft >= 0.0) == (f1 >= 0.0):
                x3, f3 = x1, f1
                x1, f1 = xt, ft
            else:
                x3, f3 = x2, f2
                x2, f2 = x1, f1
                x1, f1 = xt, ft
        root = x1 if abs(f1) <= abs(f2) else x2
        assert evals <= 14
        assert abs(root - ref) <= 1e-10


def test_solvers_reject_non_positive_pressure_or_nan_entropy():
    t_s, r_s, ok_s = solve_saturated_temperature(math.nan, 80_000.0, 0.01, 280.0)
    assert not ok_s and np.isnan(t_s) and np.isnan(r_s)

    t_s2, _, ok_s2 = solve_saturated_temperature(3500.0, -100.0, 0.01, 280.0)
    assert not ok_s2 and np.isnan(t_s2)

    t_u, ok_u = solve_unsaturated_temperature(math.nan, 80_000.0, 1000.0, 0.01, 0.5, 280.0, 290.0)
    assert not ok_u and np.isnan(t_u)


def test_saturated_and_unsaturated_solvers_deep_cold_root_and_unattainable_bounds():
    """Deep-stratosphere 0.5 hPa ascent (~39.4 K) converges; unattainable entropy returns False."""
    s_parcel = total_entropy(300.0, 0.01, 100_000.0)
    t_sol, r_sol, ok = solve_saturated_temperature(s_parcel, 50.0, 0.01, 150.0)
    assert ok
    assert 35.0 < t_sol < 45.0
    s_back, _, _ = saturated_entropy_and_derivative(t_sol, 50.0, 0.01)
    assert abs(s_back - s_parcel) <= 1e-11
    assert math.isfinite(r_sol) and r_sol >= 0.0

    # Target strictly below minimum attainable entropy above Bolton's pole must report failure,
    # never false convergence at a boundary clamp.
    t_bad, r_bad, ok_bad = solve_saturated_temperature(1000.0, 50.0, 0.01, 150.0)
    assert not ok_bad and math.isnan(t_bad) and math.isnan(r_bad)

    # Unattainable target in unsaturated solver (below saturation or absurdly high) also fails.
    t_ubad, ok_ubad = solve_unsaturated_temperature(
        1000.0, 80_000.0, 1000.0, 0.01, math.log(1000.0 / 611.2), 280.0, 290.0
    )
    assert not ok_ubad and math.isnan(t_ubad)

    t_uhi, ok_uhi = solve_unsaturated_temperature(
        1e7, 80_000.0, 1000.0, 0.01, math.log(1000.0 / 611.2), 280.0, 290.0
    )
    assert not ok_uhi and math.isnan(t_uhi)
