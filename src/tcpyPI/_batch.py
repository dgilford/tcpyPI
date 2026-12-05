"""Numba-compiled single-column and tiled-parallel batch solvers for potential intensity."""

from __future__ import annotations

import math
from typing import NamedTuple

import numpy as np

from ._numba import njit, prange
from .constants import ThermoConstants
from .parcel import Environment, lift_parcel_prepared, prepare_sounding
from .solvers import chandrupatla_next_t
from .status import (
    CAPE_FAILURE_MIN,
    CAPE_MISSING_DATA,
    CAPE_NO_BUOYANCY,
    CAPE_SOLVER_NONCONVERGENCE,
    CAPE_TOP_TRUNCATED,
    PI_COLD_SST,
    PI_HYPERCANE_NO_EQUILIBRIUM,
    PI_MISSING_HUMIDITY,
    PI_MISSING_PRESSURE,
    PI_MISSING_SST,
    PI_OK,
    PI_OK_MULTIPLE_EQUILIBRIA,
    PI_OK_OUTFLOW_AMBIGUOUS,
    PI_OK_TOP_TRUNCATED,
    PI_SOLVER_NONCONVERGENCE,
    PI_UNPHYSICAL_INPUT,
    PI_ZERO_NO_BUOYANCY,
    PI_ZERO_SUBCRITICAL,
)
from .thermodynamics import (
    density_temperature,
    mixing_ratio,
    saturation_vapor_pressure,
    vapor_pressure,
)

# 64 columns * 1 byte (uint8 status) == 64 bytes (one CPU cache line), preventing false sharing.
_TILE_COLS: int = 64
_MAX_WORKERS: int = 192

# --- Physical sanity bounds for column SST (kelvin) ---
_MIN_VALID_SST_K: float = 100.0
_MAX_VALID_SST_K: float = 373.15

# --- Eyewall fixed-point solver constants (pressures in Pa) ---
# Safety margin above max(e_s(SST), e_v) so mixing_ratio(e, p) stays strictly finite.
_VAPOR_POLE_MARGIN: float = 1.02
# Safety margin above the highest retained sounding level so launch retains >= 2 levels.
_SOUNDING_TOP_MARGIN: float = 1.001
# Initial Tarski-safe Picard step G(p_msl) = p_msl + 1.0 * F(p_msl) (never overshoots when G' >= 0).
_INITIAL_STEP_GAIN: float = 1.0
# Largest single-step pressure drop allowed on the initial trial from p_msl.
_MAX_INITIAL_STEP_RATIO: float = 0.85
# Over-relaxed secant step factor while F(p) is rising toward zero.
_SECANT_STEP_GAIN: float = 1.25
# Per-step pressure ratio clamp [min_ratio, max_ratio] during top-down bracketing.
_BRACKET_STEP_MAX_RATIO: float = 0.95
_BRACKET_STEP_MIN_RATIO: float = 0.78
# Geometric step ratio used to continue downward past a negative local peak.
_POST_PEAK_STEP_RATIO: float = 0.88
# Golden-section peak-search stopping width (1e-3 Pa resolves ultra-narrow critical humps).
_PEAK_SEARCH_TOL_PA: float = 1e-3
_MAX_PEAK_SEARCH_ITERS: int = 36
# Maximum top-down bracket steps from p_msl down to p_floor.
_MAX_BRACKET_STEPS: int = 80
# Chandrupatla bracket convergence tolerance (1e-8 Pa == 1e-10 hPa, near float64 precision).
_ROOT_TOL_PA: float = 1e-8
# Maximum acceptable bracket width if float64 ULP stagnation stops iteration early.
_MAX_CONVERGED_WIDTH_PA: float = 1e-4
_MAX_ROOT_ITERS: int = 60
# Residual threshold distinguishing a continuous root from a discontinuous T_outflow jump.
_JUMP_RESIDUAL_TOL_PA: float = 1e-2
# Fallback log-pressure shift threshold catching same-step plume nucleation + merger.
_LARGE_JUMP_LOG_P: float = 0.70
_MAX_JUMP_BISECT_ITERS: int = 18
_JUMP_BISECT_TOL_PA: float = 0.1
# Deeper-equilibrium probe parameters for shallow or multi-plume capped columns.
_SHALLOW_OUTFLOW_CHECK_PA: float = 35_000.0
_MULTI_ROOT_STEP_RATIO: float = 0.82
_MULTI_ROOT_MIN_RATIO: float = 0.48


class KernelOptions(NamedTuple):
    """Unboxed primitive configuration passed into compiled PI kernels."""

    ck_cd: float
    pseudo_adiabatic: bool
    dissipative_heating: bool
    v_reduc: float
    eye_exponent: float
    ptop: float
    sst_min: float
    p_rmw_min: float
    p_launch_cap: float
    skip_subsurface_nans: bool
    zero_missing_upper_humidity: bool
    prefer_lower_equilibrium: bool


class RmwState(NamedTuple):
    """Thermodynamic state at a candidate radius-of-maximum-winds surface pressure."""

    cape_boundary: float
    cape_saturated: float
    rat: float
    tv_surface: float
    t_outflow: float
    p_outflow: float
    p_lfc: float
    p_next_plume: float
    outflow_status: int
    ok: bool


class ColumnSolution(NamedTuple):
    """Complete solution and intermediate diagnostics for one atmospheric column."""

    vmax: float
    pmin: float
    t_outflow: float
    p_outflow: float
    status: int
    p_rmw: float
    cape_star: float
    cape_boundary: float
    cape_ambient: float
    residual: float
    evaluations: int


@njit
def _cape_failure_to_pi_status(cape_status: int) -> int:
    if cape_status == CAPE_SOLVER_NONCONVERGENCE:
        return PI_SOLVER_NONCONVERGENCE
    if cape_status == CAPE_MISSING_DATA:
        return PI_MISSING_HUMIDITY
    return PI_UNPHYSICAL_INPUT


@njit
def _invalid_rmw_state(pi_failure_status: int) -> RmwState:
    return RmwState(
        math.nan,
        math.nan,
        math.nan,
        math.nan,
        math.nan,
        math.nan,
        math.nan,
        math.nan,
        pi_failure_status,
        False,
    )


@njit
def _failed_column(status: int, evaluations: int) -> ColumnSolution:
    return ColumnSolution(
        vmax=math.nan,
        pmin=math.nan,
        t_outflow=math.nan,
        p_outflow=math.nan,
        status=status,
        p_rmw=math.nan,
        cape_star=math.nan,
        cape_boundary=math.nan,
        cape_ambient=math.nan,
        residual=math.nan,
        evaluations=evaluations,
    )


@njit
def evaluate_rmw_state(
    p_rmw: float,
    sst: float,
    es_sst: float,
    ev_surface: float,
    env: Environment,
    opts: KernelOptions,
    thermo: ThermoConstants,
) -> RmwState:
    """Evaluate boundary-layer and sea-surface saturated CAPE at candidate ``p_rmw`` (Pa)."""
    p_cap = env.p[0] if math.isinf(opts.p_launch_cap) else opts.p_launch_cap
    p_parcel = p_rmw if p_rmw < p_cap else p_cap
    if p_parcel <= es_sst or p_parcel <= ev_surface:
        return _invalid_rmw_state(PI_UNPHYSICAL_INPUT)

    r_boundary = mixing_ratio(ev_surface, p_parcel, thermo)
    ascent_m = lift_parcel_prepared(
        env.T[0],
        r_boundary,
        p_parcel,
        env,
        opts.pseudo_adiabatic,
        thermo,
    )
    if ascent_m.status >= CAPE_FAILURE_MIN:
        return _invalid_rmw_state(_cape_failure_to_pi_status(ascent_m.status))

    r_sat_sst = mixing_ratio(es_sst, p_parcel, thermo)
    ascent_s = lift_parcel_prepared(
        sst,
        r_sat_sst,
        p_parcel,
        env,
        opts.pseudo_adiabatic,
        thermo,
    )
    if ascent_s.status >= CAPE_FAILURE_MIN:
        return _invalid_rmw_state(_cape_failure_to_pi_status(ascent_s.status))

    if not opts.dissipative_heating:
        rat = 1.0
    elif ascent_s.status == CAPE_NO_BUOYANCY:
        rat = sst / env.T[0]
    else:
        rat = sst / ascent_s.t_outflow

    tv_sst = density_temperature(sst, r_sat_sst, r_sat_sst, thermo)
    tv_surface = 0.5 * (env.Tv[0] + tv_sst)
    return RmwState(
        cape_boundary=ascent_m.cape,
        cape_saturated=ascent_s.cape,
        rat=rat,
        tv_surface=tv_surface,
        t_outflow=ascent_s.t_outflow,
        p_outflow=ascent_s.p_outflow,
        p_lfc=ascent_s.p_lfc,
        p_next_plume=ascent_s.p_next_plume,
        outflow_status=ascent_s.status,
        ok=True,
    )


@njit
def pressure_drop(
    state: RmwState,
    cape_ambient: float,
    p_msl: float,
    ck_cd: float,
    rd: float,
    eye_weight: float,
) -> float:
    """Compute surface pressure (Pa) from BE02 Eq. 4 & 12.

    ``eye_weight = 0.5`` yields candidate eyewall pressure ``G(p_rmw)``;
    ``eye_weight = 0.5 * (1 + 1 / b)`` yields central minimum pressure ``pmin``.
    """
    cat = (state.cape_boundary - cape_ambient) + eye_weight * ck_cd * state.rat * (
        state.cape_saturated - state.cape_boundary
    )
    if cat < 0.0:
        cat = 0.0
    denom = rd * state.tv_surface
    exponent = -cat / denom
    if exponent < -700.0:
        return 0.0
    return p_msl * math.exp(exponent)


@njit
def _eval_pressure_residual(
    p_cand: float,
    sst: float,
    es_sst: float,
    ev_surface: float,
    env: Environment,
    cape_ambient: float,
    p_msl: float,
    opts: KernelOptions,
    thermo: ThermoConstants,
) -> tuple[float, RmwState]:
    """Evaluate fixed-point residual ``F(p) = G(p) - p`` (Pa) and ``RmwState`` at ``p_cand``."""
    state = evaluate_rmw_state(p_cand, sst, es_sst, ev_surface, env, opts, thermo)
    if not state.ok:
        return math.nan, state
    f_val = pressure_drop(state, cape_ambient, p_msl, opts.ck_cd, thermo.rd, 0.5) - p_cand
    return f_val, state


@njit
def _finalize_equilibrium(
    p_rmw: float,
    f_rmw: float,
    state: RmwState,
    cape_ambient: float,
    p_msl: float,
    opts: KernelOptions,
    thermo: ThermoConstants,
    evaluations: int,
    outflow_ambiguous: bool,
    multiple_equilibria: bool,
) -> ColumnSolution:
    eye_weight = 0.5 * (1.0 + 1.0 / opts.eye_exponent)
    pmin = pressure_drop(state, cape_ambient, p_msl, opts.ck_cd, thermo.rd, eye_weight)
    cape_diff = state.cape_saturated - state.cape_boundary

    if cape_diff <= 0.0:
        vmax = 0.0
        if state.cape_saturated <= 0.0:
            status = PI_OK_MULTIPLE_EQUILIBRIA if multiple_equilibria else PI_ZERO_NO_BUOYANCY
            t_outflow = math.nan
            p_outflow = math.nan
        else:
            status = PI_OK_MULTIPLE_EQUILIBRIA if multiple_equilibria else PI_ZERO_SUBCRITICAL
            t_outflow = state.t_outflow
            p_outflow = state.p_outflow
    else:
        vmax = opts.v_reduc * math.sqrt(opts.ck_cd * state.rat * cape_diff)
        t_outflow = state.t_outflow
        p_outflow = state.p_outflow
        if vmax <= 0.0:
            vmax = 0.0
            status = PI_OK_MULTIPLE_EQUILIBRIA if multiple_equilibria else PI_ZERO_SUBCRITICAL
        elif outflow_ambiguous:
            status = PI_OK_OUTFLOW_AMBIGUOUS
        elif multiple_equilibria:
            status = PI_OK_MULTIPLE_EQUILIBRIA
        elif state.outflow_status == CAPE_TOP_TRUNCATED:
            status = PI_OK_TOP_TRUNCATED
        else:
            status = PI_OK

    return ColumnSolution(
        vmax=vmax,
        pmin=pmin,
        t_outflow=t_outflow,
        p_outflow=p_outflow,
        status=status,
        p_rmw=p_rmw,
        cape_star=state.cape_saturated,
        cape_boundary=state.cape_boundary,
        cape_ambient=cape_ambient,
        residual=f_rmw,
        evaluations=evaluations,
    )


@njit
def _refine_peak_bracket(
    lo: float,
    hi: float,
    f_hi: float,
    state_hi: RmwState,
    sst: float,
    es_sst: float,
    ev_surface: float,
    env: Environment,
    cape_ambient: float,
    p_msl: float,
    opts: KernelOptions,
    thermo: ThermoConstants,
) -> tuple[bool, int, float, float, RmwState, float, float, RmwState, int]:
    """Golden-section peak search on ``[lo, hi]`` (``f_hi < 0``) to catch narrow positive humps."""
    inv_phi = 0.6180339887498949
    inv_phi2 = 0.3819660112501051

    g1 = lo + inv_phi2 * (hi - lo)
    g2 = lo + inv_phi * (hi - lo)

    fg2, sg2 = _eval_pressure_residual(
        g2, sst, es_sst, ev_surface, env, cape_ambient, p_msl, opts, thermo
    )
    if not sg2.ok:
        return False, sg2.outflow_status, lo, 0.0, state_hi, hi, f_hi, state_hi, 1
    if fg2 >= 0.0:
        return True, 0, g2, fg2, sg2, hi, f_hi, state_hi, 1

    fg1, sg1 = _eval_pressure_residual(
        g1, sst, es_sst, ev_surface, env, cape_ambient, p_msl, opts, thermo
    )
    if not sg1.ok:
        return False, sg1.outflow_status, lo, 0.0, state_hi, hi, f_hi, state_hi, 2
    if fg1 >= 0.0:
        return True, 0, g1, fg1, sg1, g2, fg2, sg2, 2

    gs_evals = 2
    for _ in range(_MAX_PEAK_SEARCH_ITERS):
        if hi - lo <= _PEAK_SEARCH_TOL_PA:
            break
        gs_evals += 1
        if fg1 > fg2:
            hi, f_hi, state_hi = g2, fg2, sg2
            g2, fg2, sg2 = g1, fg1, sg1
            g1 = lo + inv_phi2 * (hi - lo)
            fg1, sg1 = _eval_pressure_residual(
                g1, sst, es_sst, ev_surface, env, cape_ambient, p_msl, opts, thermo
            )
            if not sg1.ok:
                return False, sg1.outflow_status, lo, 0.0, state_hi, hi, f_hi, state_hi, gs_evals
            if fg1 >= 0.0:
                return True, 0, g1, fg1, sg1, g2, fg2, sg2, gs_evals
        else:
            lo = g1
            g1, fg1, sg1 = g2, fg2, sg2
            g2 = lo + inv_phi * (hi - lo)
            fg2, sg2 = _eval_pressure_residual(
                g2, sst, es_sst, ev_surface, env, cape_ambient, p_msl, opts, thermo
            )
            if not sg2.ok:
                return False, sg2.outflow_status, lo, 0.0, state_hi, hi, f_hi, state_hi, gs_evals
            if fg2 >= 0.0:
                return True, 0, g2, fg2, sg2, hi, f_hi, state_hi, gs_evals

    return False, 0, lo, 0.0, state_hi, hi, f_hi, state_hi, gs_evals


@njit
def _has_outflow_jump(s_lo: RmwState, s_hi: RmwState, dissipative_heating: bool) -> bool:
    """Return ``True`` when ``[lo, hi]`` crosses a potential discontinuous outflow shift."""
    if not dissipative_heating:
        return False
    lo_fin = math.isfinite(s_lo.p_outflow)
    hi_fin = math.isfinite(s_hi.p_outflow)
    if lo_fin != hi_fin:
        # When CAPE_m == 0 at the zero-CAPE* endpoint, CAPE* - CAPE_m == 0 at
        # buoyancy onset annihilates the T_s/T_o sentinel jump (F is C^0).
        if not hi_fin:
            return s_hi.cape_boundary > 0.0
        return s_lo.cape_boundary > 0.0
    if not lo_fin:
        return False
    if s_lo.p_lfc < s_hi.p_outflow:
        return True
    if math.isfinite(s_hi.p_next_plume) and s_lo.p_outflow < s_hi.p_next_plume:
        return True
    return abs(math.log(s_lo.p_outflow / s_hi.p_outflow)) > _LARGE_JUMP_LOG_P


@njit
def _resolve_outflow_jump_bracket(
    p_curr: float,
    f_curr: float,
    state_curr: RmwState,
    p_prev: float,
    f_prev: float,
    state_prev: RmwState,
    sst: float,
    es_sst: float,
    ev_surface: float,
    env: Environment,
    cape_ambient: float,
    p_msl: float,
    opts: KernelOptions,
    thermo: ThermoConstants,
) -> tuple[bool, int, float, float, RmwState, float, float, RmwState, int]:
    """Bisect outflow-regime jumps on ``[p_curr, p_prev]`` from highest pressure down.

    Ensures narrow sawtooth roots ``F(p_*^+) > 0 > F(p_*^-)`` on a higher-pressure outflow
    branch are never stepped over, and isolates smooth single-branch brackets when ``f_curr >= 0``.
    """
    hi_outer, f_hi_outer, s_hi_outer = p_prev, f_prev, state_prev
    evals = 0

    for _ in range(3):
        if not _has_outflow_jump(state_curr, s_hi_outer, True):
            break
        lo_b, f_lo_b, s_lo_b = p_curr, f_curr, state_curr
        hi_b, f_hi_b, s_hi_b = hi_outer, f_hi_outer, s_hi_outer

        for _ in range(_MAX_JUMP_BISECT_ITERS):
            if hi_b - lo_b <= _JUMP_BISECT_TOL_PA:
                break
            if not _has_outflow_jump(s_lo_b, s_hi_b, True):
                break
            mid = 0.5 * (lo_b + hi_b)
            evals += 1
            f_mid, st_mid = _eval_pressure_residual(
                mid, sst, es_sst, ev_surface, env, cape_ambient, p_msl, opts, thermo
            )
            if not st_mid.ok:
                return (
                    False,
                    st_mid.outflow_status,
                    p_curr,
                    f_curr,
                    state_curr,
                    p_prev,
                    f_prev,
                    state_prev,
                    evals,
                )

            if not _has_outflow_jump(st_mid, s_hi_b, True):
                if f_mid >= 0.0:
                    return True, 0, mid, f_mid, st_mid, hi_b, f_hi_b, s_hi_b, evals
                hi_b, f_hi_b, s_hi_b = mid, f_mid, st_mid
            else:
                lo_b, f_lo_b, s_lo_b = mid, f_mid, st_mid

        if f_lo_b >= 0.0:
            return True, 0, lo_b, f_lo_b, s_lo_b, hi_b, f_hi_b, s_hi_b, evals
        hi_outer, f_hi_outer, s_hi_outer = lo_b, f_lo_b, s_lo_b

    if f_curr >= 0.0:
        return True, 0, p_curr, f_curr, state_curr, hi_outer, f_hi_outer, s_hi_outer, evals
    return False, 0, p_curr, f_curr, state_curr, p_prev, f_prev, state_prev, evals


@njit
def _bracket_eyewall_pressure(
    p_msl: float,
    f_msl: float,
    state_msl: RmwState,
    p_floor: float,
    sst: float,
    es_sst: float,
    ev_surface: float,
    env: Environment,
    cape_ambient: float,
    opts: KernelOptions,
    thermo: ThermoConstants,
) -> tuple[int, float, float, RmwState, float, float, RmwState, int]:
    """March downward from ``p_msl`` to bracket the highest-pressure root ``F(p) == 0``."""
    p_prevprev, f_prevprev, state_prevprev = p_msl, f_msl, state_msl
    p_prev, f_prev, state_prev = p_msl, f_msl, state_msl

    p_curr = p_msl + _INITIAL_STEP_GAIN * f_msl
    if p_curr >= p_msl:
        p_curr = p_msl * (1.0 - 1e-12)
    p_curr = max(p_curr, _MAX_INITIAL_STEP_RATIO * p_msl, p_floor)

    evals = 0
    for _ in range(_MAX_BRACKET_STEPS):
        evals += 1
        f_curr, state_curr = _eval_pressure_residual(
            p_curr, sst, es_sst, ev_surface, env, cape_ambient, p_msl, opts, thermo
        )
        if not state_curr.ok:
            return state_curr.outflow_status, p_curr, 0.0, state_msl, p_msl, f_msl, state_msl, evals

        if _has_outflow_jump(state_curr, state_prev, opts.dissipative_heating):
            found_j, err_j, a, f_a, st_a, b, f_b, st_b, j_evals = _resolve_outflow_jump_bracket(
                p_curr,
                f_curr,
                state_curr,
                p_prev,
                f_prev,
                state_prev,
                sst,
                es_sst,
                ev_surface,
                env,
                cape_ambient,
                p_msl,
                opts,
                thermo,
            )
            evals += j_evals
            if err_j != 0:
                return err_j, p_curr, 0.0, state_msl, p_msl, f_msl, state_msl, evals
            if found_j:
                return 0, a, f_a, st_a, b, f_b, st_b, evals

        if f_curr >= 0.0:
            return 0, p_curr, f_curr, state_curr, p_prev, f_prev, state_prev, evals

        at_local_peak = (p_prev == p_msl or f_prev > f_prevprev) and (f_curr <= f_prev)
        at_floor_rising = (p_curr <= p_floor) and (f_curr > f_prev)
        if at_local_peak or at_floor_rising:
            hi_p = p_prevprev if at_local_peak else p_prev
            hi_f = f_prevprev if at_local_peak else f_prev
            hi_s = state_prevprev if at_local_peak else state_prev
            found, err_code, a, f_a, st_a, b, f_b, st_b, gs_evals = _refine_peak_bracket(
                p_curr,
                hi_p,
                hi_f,
                hi_s,
                sst,
                es_sst,
                ev_surface,
                env,
                cape_ambient,
                p_msl,
                opts,
                thermo,
            )
            evals += gs_evals
            if err_code != 0:
                return err_code, p_curr, 0.0, state_msl, p_msl, f_msl, state_msl, evals
            if found:
                return 0, a, f_a, st_a, b, f_b, st_b, evals

        if p_curr <= p_floor:
            return (
                PI_HYPERCANE_NO_EQUILIBRIUM,
                p_curr,
                0.0,
                state_msl,
                p_msl,
                f_msl,
                state_msl,
                evals,
            )

        if f_curr > f_prev:
            slope = (f_curr - f_prev) / (p_curr - p_prev)
            p_next = p_curr - _SECANT_STEP_GAIN * (f_curr / slope)
            min_drop = max(
                _PEAK_SEARCH_TOL_PA,
                min((1.0 - _BRACKET_STEP_MAX_RATIO) * p_curr, -f_curr),
            )
            p_next = min(p_next, p_curr - min_drop)
            p_next = max(p_next, _BRACKET_STEP_MIN_RATIO * p_curr)
        else:
            p_next = _POST_PEAK_STEP_RATIO * p_curr
        p_next = max(p_next, p_floor)

        p_prevprev, f_prevprev, state_prevprev = p_prev, f_prev, state_prev
        p_prev, f_prev, state_prev = p_curr, f_curr, state_curr
        p_curr = p_next

    return PI_HYPERCANE_NO_EQUILIBRIUM, p_curr, 0.0, state_msl, p_msl, f_msl, state_msl, evals


@njit
def _refine_eyewall_root(
    a: float,
    f_a: float,
    state_a: RmwState,
    b: float,
    f_b: float,
    state_b: RmwState,
    sst: float,
    es_sst: float,
    ev_surface: float,
    env: Environment,
    cape_ambient: float,
    p_msl: float,
    opts: KernelOptions,
    thermo: ThermoConstants,
) -> tuple[int, float, float, RmwState, RmwState, int]:
    """Refine bracket ``[a, b]`` via Chandrupatla (1997) inverse-quadratic / bisection."""
    x1, f1, s1 = a, f_a, state_a
    x2, f2, s2 = b, f_b, state_b
    x3, f3 = b, f_b
    evals = 0

    for _ in range(_MAX_ROOT_ITERS):
        width = abs(x2 - x1)
        if width <= _ROOT_TOL_PA or f1 == 0.0:
            break

        if x3 == x2:
            t = min(max(f1 / (f1 - f2), 0.05), 0.95)
        else:
            t = chandrupatla_next_t(x1, f1, x2, f2, x3, f3)

        t_lim = min(0.25, 0.5 * _ROOT_TOL_PA / width)
        t = min(max(t, t_lim), 1.0 - t_lim)

        xt = x1 + t * (x2 - x1)
        if xt == x1 or xt == x2:
            xt = 0.5 * (x1 + x2)
            if xt == x1 or xt == x2:
                break

        evals += 1
        ft, st = _eval_pressure_residual(
            xt, sst, es_sst, ev_surface, env, cape_ambient, p_msl, opts, thermo
        )
        if not st.ok:
            return st.outflow_status, x1, f1, s1, s2, evals

        if (ft >= 0.0) == (f1 >= 0.0):
            x3, f3 = x1, f1
            x1, f1, s1 = xt, ft, st
        else:
            x3, f3 = x2, f2
            x2, f2, s2 = x1, f1, s1
            x1, f1, s1 = xt, ft, st

    if abs(x2 - x1) > _MAX_CONVERGED_WIDTH_PA and f1 != 0.0 and f2 != 0.0:
        return PI_SOLVER_NONCONVERGENCE, x1, f1, s1, s2, evals

    if abs(f1) <= abs(f2):
        return 0, x1, f1, s1, s2, evals
    return 0, x2, f2, s2, s1, evals


@njit
def _probe_deeper_equilibria(
    p_upper: float,
    f_upper: float,
    state_upper: RmwState,
    other_upper: RmwState,
    p_floor: float,
    sst: float,
    es_sst: float,
    ev_surface: float,
    env: Environment,
    cape_ambient: float,
    p_msl: float,
    opts: KernelOptions,
    thermo: ThermoConstants,
) -> tuple[bool, float, float, RmwState, RmwState, int]:
    """Check whether a deeper locally stable equilibrium exists below ``p_upper``."""
    p_cur, f_cur, st_cur, oth_cur = p_upper, f_upper, state_upper, other_upper
    found_multi = False
    extra_evals = 0

    for _ in range(2):
        may_have_deeper = (
            math.isnan(st_cur.p_outflow)
            or st_cur.p_outflow > _SHALLOW_OUTFLOW_CHECK_PA
            or math.isfinite(st_cur.p_next_plume)
        )
        if not may_have_deeper:
            break

        p_limit = max(p_floor, _MULTI_ROOT_MIN_RATIO * p_msl)
        if p_cur <= p_limit:
            break

        p_prev_p, st_prev_p = p_cur, st_cur
        p_probe = p_cur * _MULTI_ROOT_STEP_RATIO
        dip_found = False
        p_dip = p_probe
        f_dip = 0.0
        st_dip = st_cur
        direct_bracket = False
        a_dir = p_probe
        f_a_dir = 0.0
        st_a_dir = st_cur

        while p_probe >= p_limit:
            extra_evals += 1
            f_p, st_p = _eval_pressure_residual(
                p_probe, sst, es_sst, ev_surface, env, cape_ambient, p_msl, opts, thermo
            )
            if not st_p.ok:
                break

            if f_p < -_ROOT_TOL_PA:
                dip_found = True
                p_dip, f_dip, st_dip = p_probe, f_p, st_p
                break

            if _has_outflow_jump(st_p, st_prev_p, opts.dissipative_heating) and f_p <= (
                p_prev_p - p_probe
            ):
                # Check just below the jump p_*^- in case F dipped negative and re-crossed >= 0.
                lo_j, f_lo_j, s_lo_j = p_probe, f_p, st_p
                hi_j, s_hi_j = p_prev_p, st_prev_p
                for _ in range(_MAX_JUMP_BISECT_ITERS):
                    if hi_j - lo_j <= _JUMP_BISECT_TOL_PA:
                        break
                    if not _has_outflow_jump(s_lo_j, s_hi_j, True):
                        break
                    mid_j = 0.5 * (lo_j + hi_j)
                    extra_evals += 1
                    fm_j, sm_j = _eval_pressure_residual(
                        mid_j, sst, es_sst, ev_surface, env, cape_ambient, p_msl, opts, thermo
                    )
                    if not sm_j.ok:
                        break
                    if not _has_outflow_jump(sm_j, s_hi_j, True):
                        hi_j, s_hi_j = mid_j, sm_j
                    else:
                        if fm_j < -_ROOT_TOL_PA:
                            direct_bracket = True
                            p_dip, f_dip, st_dip = mid_j, fm_j, sm_j
                            a_dir, f_a_dir, st_a_dir = lo_j, f_lo_j, s_lo_j
                            break
                        lo_j, f_lo_j, s_lo_j = mid_j, fm_j, sm_j
                if direct_bracket:
                    break

            if p_probe == p_limit:
                break
            p_prev_p, st_prev_p = p_probe, st_p
            p_probe = max(p_probe * _MULTI_ROOT_STEP_RATIO, p_limit)

        if direct_bracket:
            a2, fa2, sa2, b2, fb2, sb2 = a_dir, f_a_dir, st_a_dir, p_dip, f_dip, st_dip
            b_err2 = 0
        elif dip_found and p_dip > p_floor:
            b_err2, a2, fa2, sa2, b2, fb2, sb2, b_ev2 = _bracket_eyewall_pressure(
                p_dip,
                f_dip,
                st_dip,
                p_floor,
                sst,
                es_sst,
                ev_surface,
                env,
                cape_ambient,
                opts,
                thermo,
            )
            extra_evals += b_ev2
        else:
            break

        if b_err2 != 0:
            break

        if fa2 == 0.0:
            p2, f2, st_best2, st_other2 = a2, fa2, sa2, sb2
            r_err2 = 0
        else:
            r_err2, p2, f2, st_best2, st_other2, r_ev2 = _refine_eyewall_root(
                a2,
                fa2,
                sa2,
                b2,
                fb2,
                sb2,
                sst,
                es_sst,
                ev_surface,
                env,
                cape_ambient,
                p_msl,
                opts,
                thermo,
            )
            extra_evals += r_ev2

        if r_err2 != 0:
            break

        is_valid_second = (p_cur - p2 > 1.0) and (
            abs(f2) <= _JUMP_RESIDUAL_TOL_PA or st_best2.cape_saturated > st_best2.cape_boundary
        )
        if not is_valid_second:
            break

        found_multi = True
        if not opts.prefer_lower_equilibrium:
            return True, p_upper, f_upper, state_upper, other_upper, extra_evals
        p_cur, f_cur, st_cur, oth_cur = p2, f2, st_best2, st_other2

    return found_multi, p_cur, f_cur, st_cur, oth_cur, extra_evals


@njit
def solve_pi_column(
    sst: float,
    p_msl: float,
    p: np.ndarray,
    T: np.ndarray,
    R: np.ndarray,
    opts: KernelOptions,
    thermo: ThermoConstants,
    shared_log_p: np.ndarray,
    use_shared_p: bool,
) -> ColumnSolution:
    """Solve Bister & Emanuel (2002) potential intensity for one SI sounding column."""
    if math.isnan(sst):
        return _failed_column(PI_MISSING_SST, 0)
    if not math.isnan(opts.sst_min) and _MIN_VALID_SST_K < sst <= opts.sst_min:
        return _failed_column(PI_COLD_SST, 0)
    if math.isnan(p_msl):
        return _failed_column(PI_MISSING_PRESSURE, 0)

    env, prep_code = prepare_sounding(
        p,
        T,
        R,
        opts.ptop,
        opts.skip_subsurface_nans,
        opts.zero_missing_upper_humidity,
        thermo,
        shared_log_p,
        use_shared_p,
    )
    if prep_code != 0:
        return _failed_column(prep_code, 0)

    if not math.isfinite(sst) or sst <= _MIN_VALID_SST_K or sst >= _MAX_VALID_SST_K:
        return _failed_column(PI_UNPHYSICAL_INPUT, 0)
    if not math.isfinite(p_msl) or p_msl <= 0.0:
        return _failed_column(PI_UNPHYSICAL_INPUT, 0)

    es_sst = saturation_vapor_pressure(sst, thermo)
    ev_surface = vapor_pressure(env.R[0], p_msl, thermo)
    p_cap = env.p[0] if math.isinf(opts.p_launch_cap) else opts.p_launch_cap
    p_init_launch = min(p_msl, p_cap)
    if max(es_sst, ev_surface) >= min(p_msl, p_init_launch):
        return _failed_column(PI_UNPHYSICAL_INPUT, 0)

    ascent_ambient = lift_parcel_prepared(
        env.T[0], env.R[0], env.p[0], env, opts.pseudo_adiabatic, thermo
    )
    if ascent_ambient.status >= CAPE_FAILURE_MIN:
        return _failed_column(_cape_failure_to_pi_status(ascent_ambient.status), 0)
    cape_ambient = ascent_ambient.cape

    p_vap = max(es_sst, ev_surface)
    p_top_sounding = env.p[len(env.p) - 1]
    p_floor = max(opts.p_rmw_min, _VAPOR_POLE_MARGIN * p_vap, _SOUNDING_TOP_MARGIN * p_top_sounding)

    # 1. Evaluate at p_msl first for immediate zero-PI equilibrium check.
    evals = 1
    f_msl, state_msl = _eval_pressure_residual(
        p_msl, sst, es_sst, ev_surface, env, cape_ambient, p_msl, opts, thermo
    )
    if not state_msl.ok:
        return _failed_column(state_msl.outflow_status, evals)
    if abs(f_msl) <= _ROOT_TOL_PA:
        p_rmw, f_rmw, state_best, state_other = p_msl, f_msl, state_msl, state_msl
    else:
        if p_floor >= p_msl:
            return _failed_column(PI_HYPERCANE_NO_EQUILIBRIUM, evals)

        # 2. Bracket highest-pressure root on [p_floor, p_msl].
        b_err, a, f_a, state_a, b, f_b, state_b, b_evals = _bracket_eyewall_pressure(
            p_msl,
            f_msl,
            state_msl,
            p_floor,
            sst,
            es_sst,
            ev_surface,
            env,
            cape_ambient,
            opts,
            thermo,
        )
        evals += b_evals
        if b_err != 0:
            return _failed_column(b_err, evals)

        if f_a == 0.0:
            p_rmw, f_rmw, state_best, state_other = a, f_a, state_a, state_b
        else:
            # 3. Refine bracket [a, b] via Chandrupatla to 1e-8 Pa.
            r_err, p_rmw, f_rmw, state_best, state_other, r_evals = _refine_eyewall_root(
                a,
                f_a,
                state_a,
                b,
                f_b,
                state_b,
                sst,
                es_sst,
                ev_surface,
                env,
                cape_ambient,
                p_msl,
                opts,
                thermo,
            )
            evals += r_evals
            if r_err != 0:
                return _failed_column(r_err, evals)

    # 4. When shallow/capped at the upper equilibrium, check for a deeper stable equilibrium.
    multiple_equilibria = False
    if p_floor < p_rmw:
        multiple_equilibria, p_rmw, f_rmw, state_best, state_other, m_evals = (
            _probe_deeper_equilibria(
                p_rmw,
                f_rmw,
                state_best,
                state_other,
                p_floor,
                sst,
                es_sst,
                ev_surface,
                env,
                cape_ambient,
                p_msl,
                opts,
                thermo,
            )
        )
        evals += m_evals

    outflow_ambiguous = False
    if abs(f_rmw) > _JUMP_RESIDUAL_TOL_PA:
        both_zero_pi = (state_best.cape_saturated <= state_best.cape_boundary) and (
            state_other.cape_saturated <= state_other.cape_boundary
        )
        outflow_ambiguous = not both_zero_pi

    return _finalize_equilibrium(
        p_rmw,
        f_rmw,
        state_best,
        cape_ambient,
        p_msl,
        opts,
        thermo,
        evals,
        outflow_ambiguous,
        multiple_equilibria,
    )


@njit
def _store_column_outputs(
    idx: int,
    sol: ColumnSolution,
    vmax_out: np.ndarray,
    pmin_out: np.ndarray,
    tout_out: np.ndarray,
    pout_out: np.ndarray,
    status_out: np.ndarray,
    record_diag: bool,
    prmw_out: np.ndarray,
    cstar_out: np.ndarray,
    cbnd_out: np.ndarray,
    camb_out: np.ndarray,
    resid_out: np.ndarray,
    evals_out: np.ndarray,
) -> None:
    vmax_out[idx] = sol.vmax
    pmin_out[idx] = sol.pmin
    tout_out[idx] = sol.t_outflow
    pout_out[idx] = sol.p_outflow
    status_out[idx] = np.uint8(sol.status)
    if record_diag:
        prmw_out[idx] = sol.p_rmw
        cstar_out[idx] = sol.cape_star
        cbnd_out[idx] = sol.cape_boundary
        camb_out[idx] = sol.cape_ambient
        resid_out[idx] = sol.residual
        evals_out[idx] = np.int32(sol.evaluations)


@njit
def solve_pi_batch_serial(
    sst_flat: np.ndarray,
    msl_flat: np.ndarray,
    p_arr: np.ndarray,
    t_flat: np.ndarray,
    r_flat: np.ndarray,
    shared_log_p: np.ndarray,
    use_shared_p: bool,
    opts: KernelOptions,
    thermo: ThermoConstants,
    record_diag: bool,
    vmax_out: np.ndarray,
    pmin_out: np.ndarray,
    tout_out: np.ndarray,
    pout_out: np.ndarray,
    status_out: np.ndarray,
    prmw_out: np.ndarray,
    cstar_out: np.ndarray,
    cbnd_out: np.ndarray,
    camb_out: np.ndarray,
    resid_out: np.ndarray,
    evals_out: np.ndarray,
) -> None:
    """GIL-released serial batch kernel (safe inside Dask worker threads)."""
    n_cols = len(sst_flat)
    for i in range(n_cols):
        p_col = p_arr[0] if use_shared_p else p_arr[i]
        sol = solve_pi_column(
            sst_flat[i],
            msl_flat[i],
            p_col,
            t_flat[i],
            r_flat[i],
            opts,
            thermo,
            shared_log_p,
            use_shared_p,
        )
        _store_column_outputs(
            i,
            sol,
            vmax_out,
            pmin_out,
            tout_out,
            pout_out,
            status_out,
            record_diag,
            prmw_out,
            cstar_out,
            cbnd_out,
            camb_out,
            resid_out,
            evals_out,
        )


@njit(parallel=True)
def solve_pi_batch_parallel(
    sst_flat: np.ndarray,
    msl_flat: np.ndarray,
    p_arr: np.ndarray,
    t_flat: np.ndarray,
    r_flat: np.ndarray,
    shared_log_p: np.ndarray,
    use_shared_p: bool,
    opts: KernelOptions,
    thermo: ThermoConstants,
    record_diag: bool,
    vmax_out: np.ndarray,
    pmin_out: np.ndarray,
    tout_out: np.ndarray,
    pout_out: np.ndarray,
    status_out: np.ndarray,
    prmw_out: np.ndarray,
    cstar_out: np.ndarray,
    cbnd_out: np.ndarray,
    camb_out: np.ndarray,
    resid_out: np.ndarray,
    evals_out: np.ndarray,
) -> None:
    """Cyclic 64-column tiled OpenMP parallel batch kernel for multi-core execution."""
    n_cols = len(sst_flat)
    n_tiles = (n_cols + _TILE_COLS - 1) // _TILE_COLS
    n_workers = min(n_tiles, _MAX_WORKERS)
    for worker in prange(n_workers):
        for tile in range(worker, n_tiles, n_workers):
            start = tile * _TILE_COLS
            stop = start + _TILE_COLS
            if stop > n_cols:
                stop = n_cols
            for i in range(start, stop):
                p_col = p_arr[0] if use_shared_p else p_arr[i]
                sol = solve_pi_column(
                    sst_flat[i],
                    msl_flat[i],
                    p_col,
                    t_flat[i],
                    r_flat[i],
                    opts,
                    thermo,
                    shared_log_p,
                    use_shared_p,
                )
                _store_column_outputs(
                    i,
                    sol,
                    vmax_out,
                    pmin_out,
                    tout_out,
                    pout_out,
                    status_out,
                    record_diag,
                    prmw_out,
                    cstar_out,
                    cbnd_out,
                    camb_out,
                    resid_out,
                    evals_out,
                )
