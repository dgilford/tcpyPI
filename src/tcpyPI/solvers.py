"""Safeguarded root-finding routines for parcel entropy inversion and eyewall pressure."""

from __future__ import annotations

import math

from ._numba import njit
from .constants import EMANUEL_THERMO, ThermoConstants
from .thermodynamics import (
    boiling_temperature,
    saturated_entropy_and_derivative,
    saturation_vapor_pressure,
    unsaturated_entropy_and_derivative,
)


@njit
def chandrupatla_next_t(
    x1: float,
    f1: float,
    x2: float,
    f2: float,
    x3: float,
    f3: float,
) -> float:
    """Stateless Chandrupatla (1997) interpolation fraction ``t in (0, 1)`` on bracket ``[x1, x2]``.

    Tests whether inverse quadratic interpolation through ``(x1, f1), (x2, f2), (x3, f3)``
    lies strictly inside the algebraic monotonicity cone ``1 - sqrt(1 - xi) < phi < sqrt(xi)``;
    returns ``0.5`` (bisection) whenever outside the cone or degenerate.
    """
    if f1 != f3 and f2 != f3 and x3 != x2 and x1 != x2:
        xi = (x1 - x2) / (x3 - x2)
        phi = (f1 - f2) / (f3 - f2)
        if 0.0 < xi < 1.0:
            low = 1.0 - math.sqrt(1.0 - xi)
            high = math.sqrt(xi)
            if low < phi < high:
                t = (f1 / (f2 - f1)) * (f3 / (f2 - f3)) + ((x3 - x1) / (x2 - x1)) * (
                    f1 / (f3 - f1)
                ) * (f2 / (f3 - f2))
                if 0.0 < t < 1.0:
                    return t
    return 0.5


@njit
def solve_saturated_temperature(
    s_target: float,
    p: float,
    r_total: float,
    t_guess: float,
    thermo: ThermoConstants = EMANUEL_THERMO,
    tol_s: float = 1e-12,
    rtol_t: float = 1e-13,
    max_iter: int = 64,
) -> tuple[float, float, bool]:
    """Invert ``s_sat(T; p, r_total) = s_target`` on ``(50 K, T_boil(p))`` to float64 precision.

    Combines exact analytical Newton-Raphson steps with strict bracket safeguarding so
    iterates can never cross the boiling-point singularity ``e_s(T) == p``.

    Returns
    -------
    tuple[float, float, bool]
        ``(T_sat, r_sat, converged)``.
    """
    if p <= 0.0 or not math.isfinite(s_target):
        return math.nan, math.nan, False

    t_boil = boiling_temperature(p, thermo)
    # Keep strict positive dry-pressure margin below T_boil in float64, and stay strictly
    # above Bolton's denominator pole (T_freeze - bolton_b == 29.65 K) so deep-stratosphere
    # ascents (e.g. 0.5 hPa -> ~39 K) remain bracketed.
    t_high = t_boil - max(1e-9, 1e-12 * t_boil)
    t_pole = thermo.t_freeze - thermo.bolton_b
    t_low = max(1.0, t_pole + 0.1)
    if t_high <= t_low:
        return math.nan, math.nan, False

    orig_low = t_low
    orig_high = t_high
    checked_low = False
    checked_high = False
    saw_neg = False
    saw_pos = False

    T = t_guess if (t_low < t_guess < t_high) else 0.5 * (t_low + t_high)

    for _ in range(max_iter):
        es = saturation_vapor_pressure(T, thermo)
        if es >= p:
            saw_pos = True
            t_high = T
            T = 0.5 * (t_low + t_high)
            if abs(t_high - t_low) <= rtol_t * T:
                es_low = saturation_vapor_pressure(t_low, thermo)
                if es_low < p:
                    s_l, ds_l, r_l = saturated_entropy_and_derivative(t_low, p, r_total, thermo)
                    if abs(s_l - s_target) <= max(tol_s, 1e-8 * ds_l * t_low):
                        return t_low, r_l, True
                return math.nan, math.nan, False
            continue

        s_val, ds_dT, r_sat = saturated_entropy_and_derivative(T, p, r_total, thermo)
        f = s_val - s_target
        if abs(f) <= tol_s:
            return T, r_sat, True

        if f < 0.0:
            saw_neg = True
            t_low = T
            if not saw_pos and not checked_high and (orig_high - t_low) <= 1e-6 * orig_high:
                checked_high = True
                es_hi = saturation_vapor_pressure(t_high, thermo)
                if es_hi < p:
                    s_hi, _, r_hi = saturated_entropy_and_derivative(t_high, p, r_total, thermo)
                    if abs(s_hi - s_target) <= tol_s:
                        return t_high, r_hi, True
                    if s_hi >= s_target:
                        saw_pos = True
                    else:
                        # Target lies closer to T_boil than 1e-12 * T_boil; advance toward T_boil.
                        for _ in range(40):
                            t_cand = 0.5 * (t_high + t_boil)
                            if t_cand <= t_high or t_cand >= t_boil:
                                break
                            if saturation_vapor_pressure(t_cand, thermo) >= p:
                                t_boil = t_cand
                                saw_pos = True
                                break
                            t_low = t_high
                            t_high = t_cand
                            s_hi, _, r_hi = saturated_entropy_and_derivative(
                                t_high, p, r_total, thermo
                            )
                            if abs(s_hi - s_target) <= tol_s:
                                return t_high, r_hi, True
                            if s_hi >= s_target:
                                saw_pos = True
                                break
                        if not saw_pos:
                            return math.nan, math.nan, False
                        T = 0.5 * (t_low + t_high)
                        continue
        else:
            saw_pos = True
            t_high = T
            if not saw_neg and not checked_low and (t_high - orig_low) <= 1.0:
                checked_low = True
                s_low, _, r_low = saturated_entropy_and_derivative(orig_low, p, r_total, thermo)
                if not math.isfinite(s_low):
                    return math.nan, math.nan, False
                if abs(s_low - s_target) <= tol_s:
                    return orig_low, r_low, True
                if s_target < s_low:
                    return math.nan, math.nan, False
                saw_neg = True

        step = f / ds_dT
        t_next = T - step
        if t_low < t_next < t_high:
            if abs(step) <= rtol_t * T:
                es_next = saturation_vapor_pressure(t_next, thermo)
                if es_next < p:
                    s_n, ds_n, r_n = saturated_entropy_and_derivative(t_next, p, r_total, thermo)
                    if abs(s_n - s_target) <= max(tol_s, 1e-8 * ds_n * t_next):
                        return t_next, r_n, True
                if abs(f) <= max(tol_s, 1e-8 * ds_dT * T):
                    return T, r_sat, True
        else:
            t_next = 0.5 * (t_low + t_high)
            if abs(t_high - t_low) <= rtol_t * t_next:
                es_mid = saturation_vapor_pressure(t_next, thermo)
                if es_mid < p:
                    s_m, ds_m, r_m = saturated_entropy_and_derivative(t_next, p, r_total, thermo)
                    if abs(s_m - s_target) <= max(tol_s, 1e-8 * ds_m * t_next):
                        return t_next, r_m, True
                if abs(f) <= max(tol_s, 1e-8 * ds_dT * T):
                    return T, r_sat, True

        T = t_next

    return math.nan, math.nan, False


@njit
def solve_unsaturated_temperature(
    s_target: float,
    p: float,
    ev: float,
    r_vapor: float,
    log_ev_ratio: float,
    t_sat: float,
    t_guess: float,
    thermo: ThermoConstants = EMANUEL_THERMO,
    tol_s: float = 1e-12,
    rtol_t: float = 1e-13,
    max_iter: int = 64,
) -> tuple[float, bool]:
    """Invert ``s_unsat(T; p, r_vapor) = s_target`` on ``[t_sat, t_high]`` to float64 precision.

    Returns ``(T, converged)``. When ``s_target == s_sat(t_sat)``, returns ``t_sat`` in 1 check.
    """
    p_dry = p - ev
    if p_dry <= 0.0 or not math.isfinite(s_target):
        return math.nan, False

    s_at_sat, _ = unsaturated_entropy_and_derivative(t_sat, p_dry, r_vapor, log_ev_ratio, thermo)
    if not math.isfinite(s_at_sat):
        return math.nan, False
    sat_tol = max(tol_s, 1e-10)
    if abs(s_target - s_at_sat) <= sat_tol:
        return t_sat, True
    if s_target < s_at_sat - sat_tol:
        return math.nan, False

    t_low = t_sat
    t_high = max(t_guess * 2.0, t_sat + 500.0)
    while True:
        s_hi, _ = unsaturated_entropy_and_derivative(t_high, p_dry, r_vapor, log_ev_ratio, thermo)
        if not math.isfinite(s_hi):
            return math.nan, False
        if abs(s_hi - s_target) <= tol_s:
            return t_high, True
        if s_hi > s_target:
            break
        if t_high >= 1e6:
            return math.nan, False
        t_low = t_high
        t_high *= 2.0

    T = t_guess if (t_low < t_guess < t_high) else 0.5 * (t_low + t_high)

    for _ in range(max_iter):
        s_val, ds_dT = unsaturated_entropy_and_derivative(T, p_dry, r_vapor, log_ev_ratio, thermo)
        f = s_val - s_target
        if abs(f) <= tol_s:
            return T, True

        if f < 0.0:
            t_low = T
        else:
            t_high = T

        step = f / ds_dT
        t_next = T - step
        if t_low <= t_next < t_high:
            if abs(step) <= rtol_t * T:
                s_n, ds_n = unsaturated_entropy_and_derivative(
                    t_next, p_dry, r_vapor, log_ev_ratio, thermo
                )
                if abs(s_n - s_target) <= max(tol_s, 1e-8 * ds_n * t_next):
                    return t_next, True
        else:
            t_next = 0.5 * (t_low + t_high)
            if abs(t_high - t_low) <= rtol_t * t_next:
                s_m, ds_m = unsaturated_entropy_and_derivative(
                    t_next, p_dry, r_vapor, log_ev_ratio, thermo
                )
                if abs(s_m - s_target) <= max(tol_s, 1e-8 * ds_m * t_next):
                    return t_next, True
        T = t_next

    return math.nan, False
