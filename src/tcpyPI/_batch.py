"""Numba-compiled single-column and tiled-parallel batch solvers for potential intensity.

See ``docs/solver_mathematics.md`` for the complete analytical derivations and interval-Newton
completeness proofs of the eyewall fixed-point solver implemented in this module.
"""

from __future__ import annotations

import math
from typing import NamedTuple

import numpy as np

from ._numba import njit, prange
from .constants import EMANUEL_THERMO, ThermoConstants
from .parcel import (
    Environment,
    bolton_saturation_threshold,
    equilibrate_parcel_launch,
    integrate_layer_buoyancy,
    lift_parcel_prepared,
    prepare_sounding,
    step_parcel_level,
)
from .solvers import chandrupatla_next_t
from .status import (
    PARCEL_FAILURE_MIN,
    PARCEL_MISSING_DATA,
    PARCEL_NO_BUOYANCY,
    PARCEL_SOLVER_NONCONVERGENCE,
    PARCEL_TOP_TRUNCATED,
    STATUS_COLD_SST,
    STATUS_HYPERCANE_NO_EQUILIBRIUM,
    STATUS_MISSING_HUMIDITY,
    STATUS_MISSING_PRESSURE,
    STATUS_MISSING_SST,
    STATUS_OK,
    STATUS_OK_MULTIPLE_EQUILIBRIA,
    STATUS_OK_OUTFLOW_AMBIGUOUS,
    STATUS_OK_TOP_TRUNCATED,
    STATUS_SOLVER_NONCONVERGENCE,
    STATUS_UNPHYSICAL_INPUT,
    STATUS_ZERO_NO_BUOYANCY,
    STATUS_ZERO_SUBCRITICAL,
)
from .thermodynamics import (
    density_temperature,
    dln_es_dT,
    latent_heat,
    mixing_ratio,
    saturation_vapor_pressure,
    total_entropy,
    vapor_pressure,
)

# 64 columns * 1 byte (uint8 status) == 64 bytes (one CPU cache line), preventing false sharing.
_TILE_COLS: int = 64
_MAX_WORKERS: int = 192

# --- Physical sanity bounds for column SST (kelvin) ---
_MIN_VALID_SST_K: float = 100.0
_MAX_VALID_SST_K: float = 373.15

# --- Eyewall fixed-point solver constants (pressures in Pa) ---
# Safety margin above max(e_s(SST), e_s(T_0), e_v) so mixing_ratio(e, p) stays strictly finite
# and boundary-parcel launch at T_0 stays strictly below boiling even when T_0 > SST.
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
# Maximum top-down bracket steps down to p_floor.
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
# Minimum cooling (K) distinguishing a colder outflow shift in _has_colder_outflow_shift.
_MIN_OUTFLOW_COOLING_K: float = 0.02

# --- Certified Tarski + Hansen-Moore interval-Newton constants ---
# Minimum eyewall-pressure separation (Pa) distinguishing two equilibria.
_DISTINCT_ROOT_SEP_PA: float = 1.0
# Leaf width (Pa) terminating interval-Newton subdivision (matches _MAX_CONVERGED_WIDTH_PA).
_CERT_LEAF_TOL_PA: float = 1e-4
# Relative IEEE-754 float64 ULP safety pads on [G_min, G_max] and [G'_min, G'_max] enclosures.
_G_BOUND_REL_PAD: float = 1e-12
_DG_BOUND_REL_PAD: float = 1e-11
# Entropy margin (J/(kg*K)) guarding unsaturated-vs-saturated branch boundaries against ULP flips.
_LCL_BRANCH_MARGIN: float = 1e-11
# Iterated Tarski fixed-point contraction parameters.
_TARSKI_MAX_ITERS: int = 28
_TARSKI_SUBWIN_WIDE: float = 2.2
_TARSKI_SUBWIN_NARROW: float = 1.35
_TARSKI_STOP_WIDTH_PA: float = 100.0
_TARSKI_MIN_STEP_PA: float = 2.0
_TARSKI_MIN_STEP_FRAC: float = 0.005
_TARSKI_STACK_SHRINK_FRAC: float = 0.25
# Interior split margin fraction: keeping pm in [a + 0.25*(b-a), b - 0.25*(b-a)] guarantees every
# child interval shrinks by <= 0.75, bounding stack depth by ceil(ln(2e9)/ln(4/3)) = 75 < 128.
_SPLIT_MARGIN_FRAC: float = 0.25
_BNB_STACK_CAPACITY: int = 128


class KernelOptions(NamedTuple):
    """Unboxed primitive configuration passed into compiled PI kernels."""

    ck_cd: float
    pseudo_adiabatic: bool
    dissipative_heating: bool
    wind_reduction: float
    eye_exponent: float
    p_top: float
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
    j_outflow: int
    outflow_status: int
    j_outflow_m: int
    outflow_status_m: int
    failure_status: int
    ok: bool


class ColumnContext(NamedTuple):
    """Immutable per-column context shared across eyewall bracketing and root refinement."""

    sst: float
    es_sst: float
    ev_surface: float
    env: Environment
    cape_ambient: float
    p_msl: float
    p_floor: float
    opts: KernelOptions
    thermo: ThermoConstants


class Bracket(NamedTuple):
    """Sign-changing eyewall pressure bracket ``[a, b]`` with ``a <= b``."""

    found: bool
    err: int
    a: float
    f_a: float
    state_a: RmwState
    b: float
    f_b: float
    state_b: RmwState
    evals: int


class RefinedRoot(NamedTuple):
    """Converged eyewall equilibrium or collapsed outflow-jump point."""

    err: int
    p_rmw: float
    f_rmw: float
    state_best: RmwState
    state_other: RmwState
    is_jump: bool
    evals: int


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
    multiple_equilibria: bool


@njit
def _parcel_failure_to_status(cape_status: int) -> int:
    if cape_status == PARCEL_SOLVER_NONCONVERGENCE:
        return STATUS_SOLVER_NONCONVERGENCE
    if cape_status == PARCEL_MISSING_DATA:
        return STATUS_MISSING_HUMIDITY
    return STATUS_UNPHYSICAL_INPUT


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
        -1,
        0,
        -1,
        0,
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
        multiple_equilibria=False,
    )


@njit
def compute_p_floor(
    es_sst: float,
    ev_surface: float,
    env: Environment,
    p_rmw_min: float,
    thermo: ThermoConstants = EMANUEL_THERMO,
) -> float:
    """Compute the lowest valid eyewall search pressure (Pa) for ``env``.

    Includes ``e_s(T_0)`` alongside ``e_s(SST)`` and ``e_v`` so that when surface air is warmer
    than the sea (``T_0 > SST``), the boundary-layer parcel launched at ``(T_0, r_m(p), p)``
    remains strictly below its boiling point across the entire search domain ``[p_floor, p_msl]``.
    """
    es_t0 = saturation_vapor_pressure(env.T[0], thermo)
    p_vap = max(es_sst, es_t0, ev_surface)
    p_top_sounding = env.p[len(env.p) - 1]
    return max(p_rmw_min, _VAPOR_POLE_MARGIN * p_vap, _SOUNDING_TOP_MARGIN * p_top_sounding)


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
        return _invalid_rmw_state(STATUS_UNPHYSICAL_INPUT)

    r_boundary = mixing_ratio(ev_surface, p_parcel, thermo)
    ascent_m = lift_parcel_prepared(
        env.T[0],
        r_boundary,
        p_parcel,
        env,
        opts.pseudo_adiabatic,
        thermo,
    )
    if ascent_m.status >= PARCEL_FAILURE_MIN:
        return _invalid_rmw_state(_parcel_failure_to_status(ascent_m.status))

    r_sat_sst = mixing_ratio(es_sst, p_parcel, thermo)
    ascent_s = lift_parcel_prepared(
        sst,
        r_sat_sst,
        p_parcel,
        env,
        opts.pseudo_adiabatic,
        thermo,
    )
    if ascent_s.status >= PARCEL_FAILURE_MIN:
        return _invalid_rmw_state(_parcel_failure_to_status(ascent_s.status))

    if not opts.dissipative_heating:
        rat = 1.0
    elif ascent_s.status == PARCEL_NO_BUOYANCY:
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
        j_outflow=ascent_s.j_outflow,
        outflow_status=ascent_s.status,
        j_outflow_m=ascent_m.j_outflow,
        outflow_status_m=ascent_m.status,
        failure_status=0,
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
def _eval_ctx_residual(p_cand: float, ctx: ColumnContext) -> tuple[float, RmwState]:
    return _eval_pressure_residual(
        p_cand,
        ctx.sst,
        ctx.es_sst,
        ctx.ev_surface,
        ctx.env,
        ctx.cape_ambient,
        ctx.p_msl,
        ctx.opts,
        ctx.thermo,
    )


@njit
def _classify_equilibrium_status(
    state: RmwState,
    state_other: RmwState,
    vmax: float,
    is_jump: bool,
    multiple_equilibria: bool,
) -> int:
    """Classify the mutually exclusive ``PotentialIntensityStatus`` code for a converged state."""
    cape_diff = state.cape_saturated - state.cape_boundary
    if cape_diff <= 0.0 or vmax <= 0.0:
        return STATUS_ZERO_NO_BUOYANCY if state.cape_saturated <= 0.0 else STATUS_ZERO_SUBCRITICAL

    if is_jump:
        both_zero_pi = (state.cape_saturated <= state.cape_boundary) and (
            state_other.cape_saturated <= state_other.cape_boundary
        )
        if not both_zero_pi:
            return STATUS_OK_OUTFLOW_AMBIGUOUS

    if state.outflow_status == PARCEL_TOP_TRUNCATED:
        return STATUS_OK_TOP_TRUNCATED
    if multiple_equilibria:
        return STATUS_OK_MULTIPLE_EQUILIBRIA
    return STATUS_OK


@njit
def _finalize_equilibrium(
    root: RefinedRoot,
    ctx: ColumnContext,
    evaluations: int,
    multiple_equilibria: bool,
) -> ColumnSolution:
    state = root.state_best
    eye_weight = 0.5 * (1.0 + 1.0 / ctx.opts.eye_exponent)
    pmin = pressure_drop(
        state, ctx.cape_ambient, ctx.p_msl, ctx.opts.ck_cd, ctx.thermo.rd, eye_weight
    )
    cape_diff = state.cape_saturated - state.cape_boundary

    if cape_diff <= 0.0:
        vmax = 0.0
        if state.cape_saturated <= 0.0:
            t_outflow = math.nan
            p_outflow = math.nan
        else:
            t_outflow = state.t_outflow
            p_outflow = state.p_outflow
    else:
        vmax = ctx.opts.wind_reduction * math.sqrt(ctx.opts.ck_cd * state.rat * cape_diff)
        if vmax <= 0.0:
            vmax = 0.0
        t_outflow = state.t_outflow
        p_outflow = state.p_outflow

    status = _classify_equilibrium_status(
        state, root.state_other, vmax, root.is_jump, multiple_equilibria
    )
    return ColumnSolution(
        vmax=vmax,
        pmin=pmin,
        t_outflow=t_outflow,
        p_outflow=p_outflow,
        status=status,
        p_rmw=root.p_rmw,
        cape_star=state.cape_saturated,
        cape_boundary=state.cape_boundary,
        cape_ambient=ctx.cape_ambient,
        residual=root.f_rmw,
        evaluations=evaluations,
        multiple_equilibria=multiple_equilibria,
    )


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
def _has_colder_outflow_shift(s_lo: RmwState, s_hi: RmwState, dissipative_heating: bool) -> bool:
    """Detect whether ``s_lo`` switched to a colder higher-altitude layer than ``s_hi``.

    Used when probing inward (``p_lo < p_hi``) below an upper equilibrium: only a shift
    to a *strictly colder* outflow temperature (``s_hi.t_outflow - s_lo.t_outflow > 0.02 K``)
    increases ``rat = SST / T_outflow`` and amplifies the Carnot pressure drop downward to
    create a negative residual dip ``F(p) < 0`` and a deeper stable equilibrium. Isothermal
    or warming shifts across finite outflow levels cannot amplify ``rat`` downward, so they
    return ``False`` early before invoking ``_has_outflow_jump`` (including when
    ``_LARGE_JUMP_LOG_P`` would otherwise flag a large isothermal stratospheric LNB shift).
    """
    if not dissipative_heating:
        return False
    lo_fin = math.isfinite(s_lo.p_outflow)
    hi_fin = math.isfinite(s_hi.p_outflow)
    if lo_fin != hi_fin:
        return lo_fin and s_hi.cape_boundary > 0.0
    if not lo_fin:
        return False
    # Non-cooling shifts cannot increase SST / T_outflow downward to produce a negative dip.
    if (s_hi.t_outflow - s_lo.t_outflow) <= _MIN_OUTFLOW_COOLING_K:
        return False
    return _has_outflow_jump(s_lo, s_hi, dissipative_heating) or (
        s_lo.j_outflow > s_hi.j_outflow >= 0
    )


@njit
def _refine_peak_bracket(
    lo: float,
    hi: float,
    f_hi: float,
    state_hi: RmwState,
    ctx: ColumnContext,
) -> Bracket:
    """Golden-section peak predictor on ``[lo, hi]`` (``f_hi < 0``) to catch narrow humps fast."""
    inv_phi = 0.6180339887498949
    inv_phi2 = 0.3819660112501051

    g1 = lo + inv_phi2 * (hi - lo)
    g2 = lo + inv_phi * (hi - lo)

    fg2, sg2 = _eval_ctx_residual(g2, ctx)
    if not sg2.ok:
        return Bracket(False, sg2.failure_status, lo, 0.0, state_hi, hi, f_hi, state_hi, 1)
    if fg2 >= 0.0:
        return Bracket(True, 0, g2, fg2, sg2, hi, f_hi, state_hi, 1)

    fg1, sg1 = _eval_ctx_residual(g1, ctx)
    if not sg1.ok:
        return Bracket(False, sg1.failure_status, lo, 0.0, state_hi, hi, f_hi, state_hi, 2)
    if fg1 >= 0.0:
        return Bracket(True, 0, g1, fg1, sg1, g2, fg2, sg2, 2)

    gs_evals = 2
    for _ in range(_MAX_PEAK_SEARCH_ITERS):
        if hi - lo <= _PEAK_SEARCH_TOL_PA:
            break
        gs_evals += 1
        if fg1 > fg2:
            hi, f_hi, state_hi = g2, fg2, sg2
            g2, fg2, sg2 = g1, fg1, sg1
            g1 = lo + inv_phi2 * (hi - lo)
            fg1, sg1 = _eval_ctx_residual(g1, ctx)
            if not sg1.ok:
                return Bracket(
                    False, sg1.failure_status, lo, 0.0, state_hi, hi, f_hi, state_hi, gs_evals
                )
            if fg1 >= 0.0:
                return Bracket(True, 0, g1, fg1, sg1, g2, fg2, sg2, gs_evals)
        else:
            lo = g1
            g1, fg1, sg1 = g2, fg2, sg2
            g2 = lo + inv_phi * (hi - lo)
            fg2, sg2 = _eval_ctx_residual(g2, ctx)
            if not sg2.ok:
                return Bracket(
                    False, sg2.failure_status, lo, 0.0, state_hi, hi, f_hi, state_hi, gs_evals
                )
            if fg2 >= 0.0:
                return Bracket(True, 0, g2, fg2, sg2, hi, f_hi, state_hi, gs_evals)

    return Bracket(False, 0, lo, 0.0, state_hi, hi, f_hi, state_hi, gs_evals)


@njit
def _resolve_outflow_jump_bracket(
    p_curr: float,
    f_curr: float,
    state_curr: RmwState,
    p_prev: float,
    f_prev: float,
    state_prev: RmwState,
    ctx: ColumnContext,
) -> Bracket:
    """Bisect outflow-regime jumps on ``[p_curr, p_prev]`` from highest pressure down."""
    hi_outer, f_hi_outer, s_hi_outer = p_prev, f_prev, state_prev
    evals = 0

    for _ in range(3):
        if not _has_outflow_jump(state_curr, s_hi_outer, ctx.opts.dissipative_heating):
            break
        lo_b, f_lo_b, s_lo_b = p_curr, f_curr, state_curr
        hi_b, f_hi_b, s_hi_b = hi_outer, f_hi_outer, s_hi_outer

        for _ in range(_MAX_JUMP_BISECT_ITERS):
            if hi_b - lo_b <= _JUMP_BISECT_TOL_PA:
                break
            if not _has_outflow_jump(s_lo_b, s_hi_b, ctx.opts.dissipative_heating):
                break
            mid = 0.5 * (lo_b + hi_b)
            evals += 1
            f_mid, st_mid = _eval_ctx_residual(mid, ctx)
            if not st_mid.ok:
                return Bracket(
                    False,
                    st_mid.failure_status,
                    p_curr,
                    f_curr,
                    state_curr,
                    p_prev,
                    f_prev,
                    state_prev,
                    evals,
                )

            if not _has_outflow_jump(st_mid, s_hi_b, ctx.opts.dissipative_heating):
                if f_mid >= 0.0:
                    return Bracket(True, 0, mid, f_mid, st_mid, hi_b, f_hi_b, s_hi_b, evals)
                hi_b, f_hi_b, s_hi_b = mid, f_mid, st_mid
            else:
                lo_b, f_lo_b, s_lo_b = mid, f_mid, st_mid

        if f_lo_b >= 0.0:
            return Bracket(True, 0, lo_b, f_lo_b, s_lo_b, hi_b, f_hi_b, s_hi_b, evals)
        hi_outer, f_hi_outer, s_hi_outer = lo_b, f_lo_b, s_lo_b

    if f_curr >= 0.0:
        return Bracket(True, 0, p_curr, f_curr, state_curr, hi_outer, f_hi_outer, s_hi_outer, evals)
    return Bracket(False, 0, p_curr, f_curr, state_curr, p_prev, f_prev, state_prev, evals)


@njit
def _bracket_eyewall_pressure(
    p_start: float,
    f_start: float,
    state_start: RmwState,
    ctx: ColumnContext,
) -> Bracket:
    """March down from ``p_start`` (``f_start < 0``) to bracket the highest root ``<= p_start``."""
    p_floor = ctx.p_floor
    p_prevprev, f_prevprev, state_prevprev = p_start, f_start, state_start
    p_prev, f_prev, state_prev = p_start, f_start, state_start

    p_curr = p_start + _INITIAL_STEP_GAIN * f_start
    if p_curr >= p_start:
        p_curr = p_start * (1.0 - 1e-12)
    min_init_ratio = _MAX_INITIAL_STEP_RATIO if p_start == ctx.p_msl else _BRACKET_STEP_MIN_RATIO
    p_curr = max(p_curr, min_init_ratio * p_start, p_floor)

    evals = 0
    for _ in range(_MAX_BRACKET_STEPS):
        evals += 1
        f_curr, state_curr = _eval_ctx_residual(p_curr, ctx)
        if not state_curr.ok:
            return Bracket(
                False,
                state_curr.failure_status,
                p_curr,
                0.0,
                state_start,
                p_start,
                f_start,
                state_start,
                evals,
            )

        if _has_outflow_jump(state_curr, state_prev, ctx.opts.dissipative_heating):
            j_brk = _resolve_outflow_jump_bracket(
                p_curr, f_curr, state_curr, p_prev, f_prev, state_prev, ctx
            )
            evals += j_brk.evals
            if j_brk.err != 0:
                return Bracket(
                    False,
                    j_brk.err,
                    p_curr,
                    0.0,
                    state_start,
                    p_start,
                    f_start,
                    state_start,
                    evals,
                )
            if j_brk.found:
                return Bracket(
                    True,
                    0,
                    j_brk.a,
                    j_brk.f_a,
                    j_brk.state_a,
                    j_brk.b,
                    j_brk.f_b,
                    j_brk.state_b,
                    evals,
                )

        if f_curr >= 0.0:
            return Bracket(True, 0, p_curr, f_curr, state_curr, p_prev, f_prev, state_prev, evals)

        at_local_peak = (p_prev == p_start or f_prev > f_prevprev) and (f_curr <= f_prev)
        at_floor_rising = (p_curr <= p_floor) and (f_curr > f_prev)
        near_tangent = (
            p_prev != p_start
            and -f_curr < 0.05 * (p_prev - p_curr)
            and -f_prev < 0.05 * (p_prev - p_curr)
        )
        if at_local_peak or at_floor_rising or near_tangent:
            hi_p = p_prevprev if at_local_peak else p_prev
            hi_f = f_prevprev if at_local_peak else f_prev
            hi_s = state_prevprev if at_local_peak else state_prev
            gs_brk = _refine_peak_bracket(p_curr, hi_p, hi_f, hi_s, ctx)
            evals += gs_brk.evals
            if gs_brk.err != 0:
                return Bracket(
                    False,
                    gs_brk.err,
                    p_curr,
                    0.0,
                    state_start,
                    p_start,
                    f_start,
                    state_start,
                    evals,
                )
            if gs_brk.found:
                return Bracket(
                    True,
                    0,
                    gs_brk.a,
                    gs_brk.f_a,
                    gs_brk.state_a,
                    gs_brk.b,
                    gs_brk.f_b,
                    gs_brk.state_b,
                    evals,
                )

        if p_curr <= p_floor:
            return Bracket(
                False,
                STATUS_HYPERCANE_NO_EQUILIBRIUM,
                p_curr,
                0.0,
                state_start,
                p_start,
                f_start,
                state_start,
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

    return Bracket(
        False,
        STATUS_HYPERCANE_NO_EQUILIBRIUM,
        p_curr,
        0.0,
        state_start,
        p_start,
        f_start,
        state_start,
        evals,
    )


@njit
def _refine_eyewall_root(brk: Bracket, ctx: ColumnContext) -> RefinedRoot:
    """Refine opposite-sign bracket ``brk`` via Chandrupatla (1997) inverse-quadratic/bisection."""
    if brk.f_a == 0.0:
        return RefinedRoot(0, brk.a, brk.f_a, brk.state_a, brk.state_b, False, 0)
    if brk.f_b == 0.0:
        return RefinedRoot(0, brk.b, brk.f_b, brk.state_b, brk.state_a, False, 0)
    if (brk.f_a >= 0.0) == (brk.f_b >= 0.0):
        return RefinedRoot(
            STATUS_SOLVER_NONCONVERGENCE, brk.a, brk.f_a, brk.state_a, brk.state_b, False, 0
        )

    x1, f1, s1 = brk.a, brk.f_a, brk.state_a
    x2, f2, s2 = brk.b, brk.f_b, brk.state_b
    x3, f3 = brk.b, brk.f_b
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
        ft, st = _eval_ctx_residual(xt, ctx)
        if not st.ok:
            return RefinedRoot(st.failure_status, x1, f1, s1, s2, False, evals)

        if (ft >= 0.0) == (f1 >= 0.0):
            x3, f3 = x1, f1
            x1, f1, s1 = xt, ft, st
        else:
            x3, f3 = x2, f2
            x2, f2, s2 = x1, f1, s1
            x1, f1, s1 = xt, ft, st

    if abs(x2 - x1) > _MAX_CONVERGED_WIDTH_PA and f1 != 0.0 and f2 != 0.0:
        return RefinedRoot(STATUS_SOLVER_NONCONVERGENCE, x1, f1, s1, s2, False, evals)

    if abs(f1) <= abs(f2):
        p_best, f_best, s_best, s_other = x1, f1, s1, s2
    else:
        p_best, f_best, s_best, s_other = x2, f2, s2, s1

    if abs(f_best) <= _JUMP_RESIDUAL_TOL_PA:
        return RefinedRoot(0, p_best, f_best, s_best, s_other, False, evals)

    s_lo = s1 if x1 <= x2 else s2
    s_hi = s2 if x1 <= x2 else s1
    if _has_colder_outflow_shift(s_lo, s_hi, ctx.opts.dissipative_heating) or _has_outflow_jump(
        s_lo, s_hi, ctx.opts.dissipative_heating
    ):
        return RefinedRoot(0, p_best, f_best, s_best, s_other, True, evals)
    # Also handle upward jump where s_lo has warmer t_outflow than s_hi (status 4)!
    if (
        ctx.opts.dissipative_heating
        and math.isfinite(s_lo.p_outflow)
        and math.isfinite(s_hi.p_outflow)
        and abs(s_lo.t_outflow - s_hi.t_outflow) > 0.01
    ):
        return RefinedRoot(0, p_best, f_best, s_best, s_other, True, evals)

    return RefinedRoot(STATUS_SOLVER_NONCONVERGENCE, p_best, f_best, s_best, s_other, False, evals)


@njit
def _same_smooth_regime(s1: RmwState, s2: RmwState) -> bool:
    """Return ``True`` when both sea-surface and boundary plumes stay in the same regime."""
    return (
        s1.j_outflow == s2.j_outflow
        and s1.outflow_status == s2.outflow_status
        and s1.j_outflow_m == s2.j_outflow_m
        and s1.outflow_status_m == s2.outflow_status_m
    )


@njit
def _iv_mul(a1: float, a2: float, b1: float, b2: float) -> tuple[float, float]:
    """Exact interval product ``[a1, a2] * [b1, b2]``."""
    p1 = a1 * b1
    p2 = a1 * b2
    p3 = a2 * b1
    p4 = a2 * b2
    return min(min(p1, p2), min(p3, p4)), max(max(p1, p2), max(p3, p4))


@njit
def _iv_div_pos(a1: float, a2: float, d1: float, d2: float) -> tuple[float, float]:
    """Exact interval quotient ``[a1, a2] / [d1, d2]`` for ``0 < d1 <= d2``."""
    return _iv_mul(a1, a2, 1.0 / d2, 1.0 / d1)


@njit
def _reversible_trho_bounds(
    pj: float,
    t_lo: float,
    t_hi: float,
    rv_lo: float,
    rv_hi: float,
    t_par: float,
    e_par: float,
    pb: float,
    ra: float,
    rb: float,
    dra: float,
    drb: float,
    rh_l: float,
    thermo: ThermoConstants,
) -> tuple[float, float]:
    """Enclose reversible parcel ``T_rho(pj; p)`` on ``[pa, pb]``.

    On the unsaturated branch, ``r_{v,j}(p) == r_0(p)`` so ``T_rho_j'(p) < 0`` unconditionally.
    On the saturated branch, ``(ln T_rho)' = T_j'/T_j + r_{v,j}'/(eps + r_{v,j}) - r_0'/(1 + r_0)``
    is strictly non-positive whenever ``T_j'/T_j <= -|r_0'(pa)|/(1 + r_0(pb))``, yielding the exact
    endpoint ordering ``[T_rho(pb), T_rho(pa)]``; otherwise falls back unconditionally to interval
    division ``[N_j(pb) / (1 + r_0(pa)), N_j(pa) / (1 + r_0(pb))]``.
    """
    if e_par == 0.0:
        return (
            density_temperature(t_lo, 0.0, 0.0, thermo),
            density_temperature(t_hi, 0.0, 0.0, thermo),
        )
    es_thi = saturation_vapor_pressure(t_hi, thermo)
    if pj > es_thi:
        psi_min = (
            thermo.cl * math.log(t_par / t_hi)
            + latent_heat(t_par, thermo) / t_par
            - thermo.rv * math.log(rh_l)
        )
        rhs_hi = -thermo.rd / (pb - e_par) + (drb * psi_min if psi_min >= 0.0 else dra * psi_min)
        if rhs_hi < 0.0:
            pd_lo = pj - es_thi
            dlnes_hi = max(dln_es_dT(t_lo, thermo), dln_es_dT(t_hi, thermo))
            lv_lo = min(latent_heat(t_lo, thermo), latent_heat(t_hi, thermo))
            lv_hi = max(latent_heat(t_lo, thermo), latent_heat(t_hi, thermo))
            cpv_hi = max(thermo.cpvmcl * rv_lo, thermo.cpvmcl * rv_hi)
            dsdt_hi = (
                (thermo.cpd + max(ra * thermo.cl, rb * thermo.cl)) / t_lo
                + (thermo.rd * es_thi / pd_lo) * dlnes_hi
                + (cpv_hi + lv_hi * rv_hi * (pj / pd_lo) * dlnes_hi) / t_lo
                - (lv_lo * rv_lo) / (t_hi * t_hi)
            )
            if dsdt_hi > 0.0 and (rhs_hi / (dsdt_hi * t_hi)) + (-dra / (1.0 + rb)) <= 0.0:
                return (
                    t_lo * (1.0 + rv_lo / thermo.eps) / (1.0 + rb),
                    t_hi * (1.0 + rv_hi / thermo.eps) / (1.0 + ra),
                )
    return (
        t_lo * (1.0 + rv_lo / thermo.eps) / (1.0 + ra),
        t_hi * (1.0 + rv_hi / thermo.eps) / (1.0 + rb),
    )


@njit
def parcel_cape_and_tout_bounds(
    t_par: float,
    e_par: float,
    pa: float,
    pb: float,
    env: Environment,
    pseudo_adiabatic: bool,
    need_tout_bounds: bool,
    thermo: ThermoConstants,
) -> tuple[float, float, float, float, bool]:
    """Enclose ``(cape_min, cape_max, tout_min, tout_max, ok)`` for ``p_parcel in [pa, pb]``."""
    if pa <= 0.0 or pa <= e_par or saturation_vapor_pressure(t_par, thermo) >= pa:
        return 0.0, 0.0, math.nan, math.nan, False
    nlvl = len(env.p)
    ra = mixing_ratio(e_par, pa, thermo)
    rb = mixing_ratio(e_par, pb, thermo)

    if pa >= pb:
        asc = lift_parcel_prepared(t_par, ra, pa, env, pseudo_adiabatic, thermo)
        if asc.status >= PARCEL_FAILURE_MIN:
            return 0.0, 0.0, math.nan, math.nan, False
        to = env.T[0] if asc.status == PARCEL_NO_BUOYANCY else asc.t_outflow
        return asc.cape, asc.cape, to, to, True

    jmin_a = nlvl
    jmin_b = nlvl
    for j in range(nlvl):
        if jmin_b == nlvl and env.p[j] <= pb:
            jmin_b = j
        if jmin_a == nlvl and env.p[j] <= pa:
            jmin_a = j
            break

    if jmin_b == nlvl:
        return 0.0, 0.0, env.T[0], env.T[0], True

    log_pa = math.log(pa)
    log_pb = math.log(pb)
    sa = total_entropy(t_par, ra, pa, thermo)
    sb = total_entropy(t_par, rb, pb, thermo)
    tl_a, rvl_a, ok_la = equilibrate_parcel_launch(t_par, ra, pa, sa, thermo)
    tl_b, rvl_b, ok_lb = equilibrate_parcel_launch(t_par, rb, pb, sb, thermo)
    if not (ok_la and ok_lb):
        return 0.0, 0.0, math.nan, math.nan, False

    kd = thermo.rd / thermo.cpd
    km_a = (thermo.rd + ra * thermo.rv) / (thermo.cpd + ra * thermo.cpv)
    km_b = (thermo.rd + rb * thermo.rv) / (thermo.cpd + rb * thermo.cpv)

    es_tpar = saturation_vapor_pressure(t_par, thermo) if e_par > 0.0 else 1.0
    dra = -thermo.eps * e_par / ((pa - e_par) * (pa - e_par)) if e_par > 0.0 else 0.0
    drb = -thermo.eps * e_par / ((pb - e_par) * (pb - e_par)) if e_par > 0.0 else 0.0
    rh_l = min(1.0, e_par / es_tpar) if e_par > 0.0 else 1.0

    if pseudo_adiabatic or e_par <= es_tpar * (1.0 + 0.5e-14):
        trho_l_max = density_temperature(tl_a, ra if not pseudo_adiabatic else rvl_a, rvl_a, thermo)
    else:
        trho_l_max = tl_a * (1.0 + rvl_a / thermo.eps) / (1.0 + rb)

    tv_pa = env.Tv[jmin_a] if jmin_a < nlvl else env.Tv[nlvl - 1]
    t_pa = env.T[jmin_a] if jmin_a < nlvl else env.T[nlvl - 1]
    if 0 < jmin_a < nlvl:
        wa = (log_pa - env.log_p[jmin_a]) / (env.log_p[jmin_a - 1] - env.log_p[jmin_a])
        tv_pa += wa * (env.Tv[jmin_a - 1] - env.Tv[jmin_a])
        t_pa += wa * (env.T[jmin_a - 1] - env.T[jmin_a])
    tv_pb = env.Tv[jmin_b]
    t_pb = env.T[jmin_b]
    if jmin_b > 0:
        wb = (log_pb - env.log_p[jmin_b]) / (env.log_p[jmin_b - 1] - env.log_p[jmin_b])
        tv_pb += wb * (env.Tv[jmin_b - 1] - env.Tv[jmin_b])
        t_pb += wb * (env.T[jmin_b - 1] - env.T[jmin_b])

    tp_b, rp_b, lp_b = tl_b, rvl_b, log_pb
    tv_env_min_band = min(tv_pa, tv_pb)
    tv_env_max_band = max(tv_pa, tv_pb)
    t_env_min_band = min(t_pa, t_pb)
    t_env_max_band = max(t_pa, t_pb)

    for j in range(jmin_b, jmin_a):
        pj = env.p[j]
        lpj = env.log_p[j]
        tv_env_min_band = min(tv_env_min_band, env.Tv[j])
        tv_env_max_band = max(tv_env_max_band, env.Tv[j])
        t_env_min_band = min(t_env_min_band, env.T[j])
        t_env_max_band = max(t_env_max_band, env.T[j])
        tg_b, rg_b, ok_b = step_parcel_level(
            pj, lpj, t_par, rb, pb, log_pb, sb, kd, km_b, tp_b, rp_b, lp_b, thermo
        )
        if not ok_b:
            return 0.0, 0.0, math.nan, math.nan, False
        tp_b, rp_b, lp_b = tg_b, rg_b, lpj

    tg_ba, rg_ba, ok_ba = step_parcel_level(
        pa, log_pa, t_par, rb, pb, log_pb, sb, kd, km_b, tp_b, rp_b, lp_b, thermo
    )
    if not ok_ba:
        return 0.0, 0.0, math.nan, math.nan, False

    if pseudo_adiabatic:
        trho_pa_min = density_temperature(tg_ba, rg_ba, rg_ba, thermo)
    else:
        trho_pa_min, _ = _reversible_trho_bounds(
            pa,
            min(tg_ba, tl_a),
            max(tg_ba, tl_a),
            min(rg_ba, rvl_a),
            max(rg_ba, rvl_a),
            t_par,
            e_par,
            pb,
            ra,
            rb,
            dra,
            drb,
            rh_l,
            thermo,
        )

    dlogp_band = log_pb - log_pa
    b_band_max = trho_l_max - tv_env_min_band
    b_band_min = trho_pa_min - tv_env_max_band

    work_max_band = thermo.rd * max(0.0, b_band_max) * dlogp_band
    work_max = work_max_band
    work_min = thermo.rd * min(0.0, b_band_min) * dlogp_band
    cape_max = work_max
    cape_min = 0.0

    tout_min = math.inf
    tout_max = -math.inf

    if jmin_a == nlvl:
        if need_tout_bounds:
            if b_band_max > 0.0 and b_band_min <= 0.0:
                tout_min = min(tout_min, t_env_min_band)
                tout_max = max(tout_max, t_env_max_band)
            if cape_min <= 0.0:
                tout_min = min(tout_min, env.T[0])
                tout_max = max(tout_max, env.T[0])
            if b_band_max > 0.0:
                tout_min = min(tout_min, env.T[nlvl - 1])
                tout_max = max(tout_max, env.T[nlvl - 1])
            if not math.isfinite(tout_min):
                tout_min, tout_max = env.T[0], env.T[0]
        return cape_min, cape_max, tout_min, tout_max, True

    b_lo_min = trho_pa_min - tv_pa
    b_lo_max = trho_l_max - tv_pa
    lp_lower = log_pa

    tp_a, rp_a, lp_a = tl_a, rvl_a, log_pa
    tp_b2, rp_b2, lp_b2 = tg_ba, rg_ba, log_pa

    c0_pk, c0_lo, c0_hi = -1.0, 0.0, 0.0
    c1_pk, c1_lo, c1_hi = -1.0, 0.0, 0.0
    c2_pk, c2_lo, c2_hi = -1.0, 0.0, 0.0
    c3_pk, c3_lo, c3_hi = -1.0, 0.0, 0.0
    ov_pk, ov_lo, ov_hi = -1.0, math.inf, -math.inf
    n_cand = 0

    b_last_max = b_lo_max

    for j in range(jmin_a, nlvl):
        pj = env.p[j]
        lpj = env.log_p[j]

        tga, rga, oka = step_parcel_level(
            pj, lpj, t_par, ra, pa, log_pa, sa, kd, km_a, tp_a, rp_a, lp_a, thermo
        )
        tgb, rgb, okb = step_parcel_level(
            pj, lpj, t_par, rb, pb, log_pb, sb, kd, km_b, tp_b2, rp_b2, lp_b2, thermo
        )
        if not (oka and okb):
            return 0.0, 0.0, math.nan, math.nan, False
        tp_a, rp_a, lp_a = tga, rga, lpj
        tp_b2, rp_b2, lp_b2 = tgb, rgb, lpj

        t_hi = max(tga, tgb)
        t_lo = min(tga, tgb)
        rv_hi = max(rga, rgb)
        rv_lo = min(rga, rgb)
        if pseudo_adiabatic:
            trho_hi = density_temperature(t_hi, rv_hi, rv_hi, thermo)
            trho_lo = density_temperature(t_lo, rv_lo, rv_lo, thermo)
        else:
            trho_lo, trho_hi = _reversible_trho_bounds(
                pj, t_lo, t_hi, rv_lo, rv_hi, t_par, e_par, pb, ra, rb, dra, drb, rh_l, thermo
            )

        b_up_max = trho_hi - env.Tv[j]
        b_up_min = trho_lo - env.Tv[j]
        depth = lp_lower - lpj

        w_min_next, pk_min, _ = integrate_layer_buoyancy(
            work_min, b_lo_min, b_up_min, depth, thermo.rd
        )
        w_max_next, pk_max, _ = integrate_layer_buoyancy(
            work_max, b_lo_max, b_up_max, depth, thermo.rd
        )

        if b_lo_min > 0.0 and b_up_min <= 0.0:
            if pk_min > cape_min:
                cape_min = pk_min
        elif j == nlvl - 1 and b_up_min > 0.0:
            if w_min_next > cape_min:
                cape_min = w_min_next

        if b_lo_max > 0.0 and b_up_max <= 0.0:
            if pk_max > cape_max:
                cape_max = pk_max
        elif b_lo_max > 0.0 and b_up_min <= 0.0 < b_up_max:
            pk_at_zero = work_max + 0.5 * thermo.rd * depth * b_lo_max
            if pk_at_zero > cape_max:
                cape_max = pk_at_zero
        if j == nlvl - 1 and b_up_max > 0.0:
            if w_max_next > cape_max:
                cape_max = w_max_next

        if need_tout_bounds and b_lo_max > 0.0 and b_up_min <= 0.0:
            pk_cand = pk_max if b_up_max <= 0.0 else (work_max + 0.5 * thermo.rd * depth * b_lo_max)
            t_prev_env = env.T[j - 1] if j > 0 else env.T[j]
            if j == jmin_a and jmin_a > 0:
                t_upper_bound_end = env.T[jmin_a - 1] if jmin_b < jmin_a else t_pb
                t_lower_min = min(t_pa, t_upper_bound_end)
                t_lower_max = max(t_pa, t_upper_bound_end)
            else:
                t_lower_min = t_prev_env
                t_lower_max = t_prev_env

            if b_lo_min > 0.0 and b_up_max <= 0.0:
                f_min = b_lo_min / (b_lo_min - b_up_min)
                f_max = b_lo_max / (b_lo_max - b_up_max)
                t_c_lo = min(
                    (1.0 - f_min) * t_lower_min + f_min * env.T[j],
                    (1.0 - f_max) * t_lower_min + f_max * env.T[j],
                )
                t_c_hi = max(
                    (1.0 - f_min) * t_lower_max + f_min * env.T[j],
                    (1.0 - f_max) * t_lower_max + f_max * env.T[j],
                )
            else:
                t_c_lo = min(t_lower_min, env.T[j])
                t_c_hi = max(t_lower_max, env.T[j])

            if n_cand == 0:
                c0_pk, c0_lo, c0_hi = pk_cand, t_c_lo, t_c_hi
            elif n_cand == 1:
                c1_pk, c1_lo, c1_hi = pk_cand, t_c_lo, t_c_hi
            elif n_cand == 2:
                c2_pk, c2_lo, c2_hi = pk_cand, t_c_lo, t_c_hi
            elif n_cand == 3:
                c3_pk, c3_lo, c3_hi = pk_cand, t_c_lo, t_c_hi
            else:
                if pk_cand > ov_pk:
                    ov_pk = pk_cand
                if t_c_lo < ov_lo:
                    ov_lo = t_c_lo
                if t_c_hi > ov_hi:
                    ov_hi = t_c_hi
            n_cand += 1

        work_min = w_min_next
        work_max = w_max_next
        b_lo_min = b_up_min
        b_lo_max = b_up_max
        lp_lower = lpj
        b_last_max = b_up_max

    if need_tout_bounds:
        if b_band_max > 0.0 and b_band_min <= 0.0 and work_max_band + 1e-9 >= cape_min:
            tout_min = min(tout_min, t_env_min_band)
            tout_max = max(tout_max, t_env_max_band)
        if n_cand >= 1 and c0_pk + 1e-9 >= cape_min:
            tout_min, tout_max = min(tout_min, c0_lo), max(tout_max, c0_hi)
        if n_cand >= 2 and c1_pk + 1e-9 >= cape_min:
            tout_min, tout_max = min(tout_min, c1_lo), max(tout_max, c1_hi)
        if n_cand >= 3 and c2_pk + 1e-9 >= cape_min:
            tout_min, tout_max = min(tout_min, c2_lo), max(tout_max, c2_hi)
        if n_cand >= 4 and c3_pk + 1e-9 >= cape_min:
            tout_min, tout_max = min(tout_min, c3_lo), max(tout_max, c3_hi)
        if n_cand >= 5 and ov_pk + 1e-9 >= cape_min:
            tout_min, tout_max = min(tout_min, ov_lo), max(tout_max, ov_hi)
        if b_last_max > 0.0 and work_max + 1e-9 >= cape_min:
            tout_min = min(tout_min, env.T[nlvl - 1])
            tout_max = max(tout_max, env.T[nlvl - 1])
        if cape_min <= 0.0:
            tout_min = min(tout_min, env.T[0])
            tout_max = max(tout_max, env.T[0])
        if not math.isfinite(tout_min):
            tout_min = env.t_min
            tout_max = max(env.T[0], env.T[nlvl - 1])

    return cape_min, cape_max, tout_min, tout_max, True


@njit
def fast_cape_upper_and_tout_min(
    t_par: float,
    e_par: float,
    pa: float,
    pb: float,
    env: Environment,
    pseudo_adiabatic: bool,
    need_tout_min: bool,
    thermo: ThermoConstants,
) -> tuple[float, float, bool]:
    """Single-ascent (``pa`` only) upper bound on ``CAPE(p)`` and lower bound on ``T_out(p)``."""
    if pa <= 0.0 or pa <= e_par or saturation_vapor_pressure(t_par, thermo) >= pa:
        return 0.0, math.nan, False
    nlvl = len(env.p)
    ra = mixing_ratio(e_par, pa, thermo)
    rb = mixing_ratio(e_par, pb, thermo)

    jmin_a = nlvl
    jmin_b = nlvl
    for j in range(nlvl):
        if jmin_b == nlvl and env.p[j] <= pb:
            jmin_b = j
        if jmin_a == nlvl and env.p[j] <= pa:
            jmin_a = j
            break
    if jmin_b == nlvl:
        return 0.0, env.T[0], True

    log_pa = math.log(pa)
    log_pb = math.log(pb)
    sa = total_entropy(t_par, ra, pa, thermo)
    tl_a, rvl_a, ok_la = equilibrate_parcel_launch(t_par, ra, pa, sa, thermo)
    if not ok_la:
        return 0.0, math.nan, False

    es_tpar = saturation_vapor_pressure(t_par, thermo) if e_par > 0.0 else 1.0
    dra = -thermo.eps * e_par / ((pa - e_par) * (pa - e_par)) if e_par > 0.0 else 0.0
    drb = -thermo.eps * e_par / ((pb - e_par) * (pb - e_par)) if e_par > 0.0 else 0.0
    rh_l = min(1.0, e_par / es_tpar) if e_par > 0.0 else 1.0

    if pseudo_adiabatic or e_par <= es_tpar * (1.0 + 0.5e-14):
        trho_l_max = density_temperature(tl_a, ra if not pseudo_adiabatic else rvl_a, rvl_a, thermo)
    else:
        trho_l_max = tl_a * (1.0 + rvl_a / thermo.eps) / (1.0 + rb)

    tv_pa = env.Tv[jmin_a] if jmin_a < nlvl else env.Tv[nlvl - 1]
    t_pa = env.T[jmin_a] if jmin_a < nlvl else env.T[nlvl - 1]
    if 0 < jmin_a < nlvl:
        wa = (log_pa - env.log_p[jmin_a]) / (env.log_p[jmin_a - 1] - env.log_p[jmin_a])
        tv_pa += wa * (env.Tv[jmin_a - 1] - env.Tv[jmin_a])
        t_pa += wa * (env.T[jmin_a - 1] - env.T[jmin_a])
    tv_pb = env.Tv[jmin_b]
    t_pb = env.T[jmin_b]
    if jmin_b > 0:
        wb = (log_pb - env.log_p[jmin_b]) / (env.log_p[jmin_b - 1] - env.log_p[jmin_b])
        tv_pb += wb * (env.Tv[jmin_b - 1] - env.Tv[jmin_b])
        t_pb += wb * (env.T[jmin_b - 1] - env.T[jmin_b])

    work_max = 0.0
    tout_min = env.T[0]
    if pa < pb:
        lp_cur = log_pb
        tv_cur = tv_pb
        t_cur = t_pb
        for j in range(jmin_b, jmin_a):
            lp_next = env.log_p[j]
            tv_next = env.Tv[j]
            t_next = env.T[j]
            b_seg = trho_l_max - min(tv_cur, tv_next)
            if b_seg > 0.0:
                work_max += thermo.rd * b_seg * (lp_cur - lp_next)
                if need_tout_min:
                    tout_min = min(tout_min, min(t_cur, t_next))
            lp_cur, tv_cur, t_cur = lp_next, tv_next, t_next
        if lp_cur > log_pa:
            b_seg = trho_l_max - min(tv_cur, tv_pa)
            if b_seg > 0.0:
                work_max += thermo.rd * b_seg * (lp_cur - log_pa)
                if need_tout_min:
                    tout_min = min(tout_min, min(t_cur, t_pa))

    if jmin_a == nlvl:
        if need_tout_min and work_max > 0.0:
            tout_min = min(tout_min, env.T[nlvl - 1])
        return work_max, tout_min, True

    cape_max = work_max
    b_lo_max = trho_l_max - tv_pa
    lp_lower = log_pa
    kd = thermo.rd / thermo.cpd
    km_a = (thermo.rd + ra * thermo.rv) / (thermo.cpd + ra * thermo.cpv)
    tp_a, rp_a, lp_a = tl_a, rvl_a, log_pa

    for j in range(jmin_a, nlvl):
        pj = env.p[j]
        lpj = env.log_p[j]
        tga, rga, oka = step_parcel_level(
            pj, lpj, t_par, ra, pa, log_pa, sa, kd, km_a, tp_a, rp_a, lp_a, thermo
        )
        if not oka:
            return 0.0, math.nan, False
        tp_a, rp_a, lp_a = tga, rga, lpj

        if pseudo_adiabatic or e_par == 0.0:
            trho_hi = density_temperature(tga, rga, rga, thermo)
        else:
            t_lo_lb = 35.0
            if e_par <= es_tpar * (1.0 + 0.5e-14):
                t_lo_lb = max(35.0, t_par * math.exp(kd * (lpj - log_pb)))
            _, trho_hi = _reversible_trho_bounds(
                pj,
                min(tga, t_lo_lb),
                tga,
                0.0,
                rga,
                t_par,
                e_par,
                pb,
                ra,
                rb,
                dra,
                drb,
                rh_l,
                thermo,
            )

        b_up_max = trho_hi - env.Tv[j]
        depth = lp_lower - lpj
        w_max_next, pk_max, _ = integrate_layer_buoyancy(
            work_max, b_lo_max, b_up_max, depth, thermo.rd
        )

        if b_lo_max > 0.0:
            if b_up_max <= 0.0:
                if pk_max > cape_max:
                    cape_max = pk_max
            elif w_max_next > cape_max:
                cape_max = w_max_next
            if need_tout_min:
                t_prev_e = (
                    t_pa if (j == jmin_a and jmin_a > 0) else (env.T[j - 1] if j > 0 else env.T[j])
                )
                tout_min = min(tout_min, min(t_prev_e, env.T[j]))
        elif b_up_max > 0.0:
            if w_max_next > cape_max:
                cape_max = w_max_next
            if need_tout_min:
                tout_min = min(tout_min, env.T[j])

        work_max = w_max_next
        b_lo_max = b_up_max
        lp_lower = lpj

    return cape_max, tout_min, True


@njit
def fast_g_lower_bound(a: float, b: float, ctx: ColumnContext) -> tuple[float, bool]:
    """Single-ascent rigorous lower bound ``g_min <= G(p)`` on ``[a, b]``."""
    env = ctx.env
    thermo = ctx.thermo
    if ctx.opts.dissipative_heating:
        al_glob_max = 0.5 * ctx.opts.ck_cd * (ctx.sst / min(env.t_min, env.T[0]))
    else:
        al_glob_max = 0.5 * ctx.opts.ck_cd
    if al_glob_max > 1.0:
        gm_lo, _, ok_full = exact_g_interval_bounds(a, b, ctx)
        return gm_lo, ok_full

    p_cap = env.p[0] if math.isinf(ctx.opts.p_launch_cap) else ctx.opts.p_launch_cap
    pa = min(a, p_cap)
    pb = min(b, p_cap)

    cs_max, to_min, ok_s = fast_cape_upper_and_tout_min(
        ctx.sst,
        ctx.es_sst,
        pa,
        pb,
        env,
        ctx.opts.pseudo_adiabatic,
        ctx.opts.dissipative_heating,
        thermo,
    )
    if not ok_s:
        return 0.0, False
    cm_max, _, ok_m = fast_cape_upper_and_tout_min(
        env.T[0], ctx.ev_surface, pa, pb, env, ctx.opts.pseudo_adiabatic, False, thermo
    )
    if not ok_m:
        return 0.0, False

    if not ctx.opts.dissipative_heating:
        al_min = 0.5 * ctx.opts.ck_cd
        al_max = al_min
    else:
        t_hi_env = max(env.T[0], env.T[len(env.T) - 1])
        for j in range(len(env.T)):
            if env.T[j] > t_hi_env:
                t_hi_env = env.T[j]
        al_min = 0.5 * ctx.opts.ck_cd * (ctx.sst / t_hi_env)
        al_max = min(1.0, 0.5 * ctx.opts.ck_cd * (ctx.sst / to_min))

    cat_hi = max(
        0.0,
        al_min * cs_max + (1.0 - al_min) * cm_max - ctx.cape_ambient,
        al_max * cs_max + (1.0 - al_max) * cm_max - ctx.cape_ambient,
    )
    rs_b = mixing_ratio(ctx.es_sst, pb, thermo)
    tv_s_min = 0.5 * (env.Tv[0] + density_temperature(ctx.sst, rs_b, rs_b, thermo))
    exp_min = -cat_hi / (thermo.rd * tv_s_min)
    g_min = 0.0 if exp_min < -700.0 else ctx.p_msl * math.exp(exp_min) * (1.0 - _G_BOUND_REL_PAD)
    return g_min, True


@njit
def exact_g_interval_bounds(a: float, b: float, ctx: ColumnContext) -> tuple[float, float, bool]:
    """Unconditional zeroth-order enclosure ``[g_min, g_max]`` of ``G(p)`` on ``[a, b]``."""
    env = ctx.env
    thermo = ctx.thermo
    p_cap = env.p[0] if math.isinf(ctx.opts.p_launch_cap) else ctx.opts.p_launch_cap
    pa = min(a, p_cap)
    pb = min(b, p_cap)

    cs_min, cs_max, to_min, to_max, ok_s = parcel_cape_and_tout_bounds(
        ctx.sst,
        ctx.es_sst,
        pa,
        pb,
        env,
        ctx.opts.pseudo_adiabatic,
        ctx.opts.dissipative_heating,
        thermo,
    )
    if not ok_s:
        return 0.0, ctx.p_msl, False

    cm_min, cm_max, _, _, ok_m = parcel_cape_and_tout_bounds(
        env.T[0], ctx.ev_surface, pa, pb, env, ctx.opts.pseudo_adiabatic, False, thermo
    )
    if not ok_m:
        return 0.0, ctx.p_msl, False

    if not ctx.opts.dissipative_heating:
        al_min = 0.5 * ctx.opts.ck_cd
        al_max = al_min
    else:
        al_min = 0.5 * ctx.opts.ck_cd * (ctx.sst / to_max)
        al_max = 0.5 * ctx.opts.ck_cd * (ctx.sst / to_min)

    cat_hi = -math.inf
    cat_lo = math.inf
    for al in (al_min, al_max):
        c_hi = al * cs_max + (1.0 - al) * (cm_max if al <= 1.0 else cm_min) - ctx.cape_ambient
        c_lo = al * cs_min + (1.0 - al) * (cm_min if al <= 1.0 else cm_max) - ctx.cape_ambient
        if c_hi > cat_hi:
            cat_hi = c_hi
        if c_lo < cat_lo:
            cat_lo = c_lo

    cat_hi = max(0.0, cat_hi)
    cat_lo = max(0.0, cat_lo)

    rs_a = mixing_ratio(ctx.es_sst, pa, thermo)
    rs_b = mixing_ratio(ctx.es_sst, pb, thermo)
    tv_s_max = 0.5 * (env.Tv[0] + density_temperature(ctx.sst, rs_a, rs_a, thermo))
    tv_s_min = 0.5 * (env.Tv[0] + density_temperature(ctx.sst, rs_b, rs_b, thermo))

    exp_min = -cat_hi / (thermo.rd * tv_s_min)
    g_min = 0.0 if exp_min < -700.0 else ctx.p_msl * math.exp(exp_min) * (1.0 - _G_BOUND_REL_PAD)
    exp_max = -cat_lo / (thermo.rd * tv_s_max)
    g_max = 0.0 if exp_max < -700.0 else ctx.p_msl * math.exp(exp_max) * (1.0 + _G_BOUND_REL_PAD)
    return g_min, g_max, True


@njit
def _level_state_and_deriv_bounds(
    pj: float,
    lpj: float,
    t_par: float,
    e_par: float,
    es_tpar0: float,
    p_lo: float,
    log_plo: float,
    r_lo: float,
    dr_lo: float,
    s_lo: float,
    ds0_lo: float,
    km_lo: float,
    tp_lo: float,
    rp_lo: float,
    lp_lo: float,
    p_hi: float,
    log_phi: float,
    r_hi: float,
    dr_hi: float,
    s_hi: float,
    ds0_hi: float,
    km_hi: float,
    tp_hi: float,
    rp_hi: float,
    lp_hi: float,
    kd: float,
    pseudo_adiabatic: bool,
    thermo: ThermoConstants,
) -> tuple[float, float, float, float, float, float, float, float, bool]:
    """Step parcel at ``pj <= p_lo`` and enclose ``(T_rho, dT_rho/dp)`` across LCL kinks."""
    tga, rga, oka = step_parcel_level(
        pj, lpj, t_par, r_lo, p_lo, log_plo, s_lo, kd, km_lo, tp_lo, rp_lo, lp_lo, thermo
    )
    tgb, rgb, okb = step_parcel_level(
        pj, lpj, t_par, r_hi, p_hi, log_phi, s_hi, kd, km_hi, tp_hi, rp_hi, lp_hi, thermo
    )
    if not (oka and okb):
        return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False

    tj_min, tj_max = min(tga, tgb), max(tga, tgb)
    rv_min, rv_max = min(rga, rgb), max(rga, rgb)

    if e_par == 0.0:
        dtj_lo = -kd * tj_max / p_lo
        dtj_hi = -kd * tj_min / p_hi
        drv_lo, drv_hi = 0.0, 0.0
    else:
        _, _, _, ssat_a = bolton_saturation_threshold(pj, r_lo, thermo)
        _, _, _, ssat_b = bolton_saturation_threshold(pj, r_hi, thermo)
        might_be_dry = (s_lo >= ssat_a - _LCL_BRANCH_MARGIN) or (
            s_hi >= ssat_b - _LCL_BRANCH_MARGIN
        )
        might_be_sat = (s_lo <= ssat_a + _LCL_BRANCH_MARGIN) or (
            s_hi <= ssat_b + _LCL_BRANCH_MARGIN
        )
        if e_par > es_tpar0 * (1.0 + 0.5e-14):
            if e_par < es_tpar0 * (1.0 + 1.5e-14):
                return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False
            might_be_dry = False
            might_be_sat = True

        dtj_lo = math.inf
        dtj_hi = -math.inf
        drv_lo = math.inf
        drv_hi = -math.inf

        if might_be_dry:
            dlnes_u_lo = min(dln_es_dT(tj_min, thermo), dln_es_dT(tj_max, thermo))
            dlnes_u_hi = max(dln_es_dT(tj_min, thermo), dln_es_dT(tj_max, thermo))
            lv_u_lo = min(latent_heat(tj_min, thermo), latent_heat(tj_max, thermo))
            lv_u_hi = max(latent_heat(tj_min, thermo), latent_heat(tj_max, thermo))
            hp_lo = thermo.cpv / tj_max + thermo.rv * dlnes_u_lo - lv_u_hi / (tj_min * tj_min)
            hp_hi = thermo.cpv / tj_min + thermo.rv * dlnes_u_hi - lv_u_lo / (tj_max * tj_max)
            if hp_lo <= 0.0:
                return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False
            tc_min = tj_min - thermo.t_freeze
            tc_max = tj_max - thermo.t_freeze
            tc_par = t_par - thermo.t_freeze
            h_par = (
                thermo.cl * math.log(t_par)
                + latent_heat(t_par, thermo) / t_par
                + thermo.rv * thermo.bolton_a * tc_par / (thermo.bolton_b + tc_par)
            )
            h_lo = (
                thermo.cl * math.log(tj_min)
                + latent_heat(tj_min, thermo) / tj_min
                + thermo.rv * thermo.bolton_a * tc_min / (thermo.bolton_b + tc_min)
            )
            h_hi = (
                thermo.cl * math.log(tj_max)
                + latent_heat(tj_max, thermo) / tj_max
                + thermo.rv * thermo.bolton_a * tc_max / (thermo.bolton_b + tc_max)
            )
            bracket_lo = thermo.rv * (log_plo - lpj) + (h_lo - h_par)
            bracket_hi = thermo.rv * (log_phi - lpj) + (h_hi - h_par)
            r_br_lo, r_br_hi = _iv_mul(dr_lo, dr_hi, bracket_lo, bracket_hi)
            rhs_u_lo = -(thermo.rd + r_lo * thermo.rv) / p_lo - r_br_hi
            rhs_u_hi = -(thermo.rd + r_hi * thermo.rv) / p_hi - r_br_lo
            r_hp_lo, r_hp_hi = _iv_mul(r_hi, r_lo, hp_lo, hp_hi)
            den_u_lo = thermo.cpd / tj_max + r_hp_lo
            den_u_hi = thermo.cpd / tj_min + r_hp_hi
            if den_u_lo <= 0.0:
                return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False
            du_lo, du_hi = _iv_div_pos(rhs_u_lo, rhs_u_hi, den_u_lo, den_u_hi)
            dtj_lo = min(dtj_lo, du_lo)
            dtj_hi = max(dtj_hi, du_hi)
            drv_lo = min(drv_lo, dr_lo)
            drv_hi = max(drv_hi, dr_hi)

        if might_be_sat:
            cl_ln_lo, cl_ln_hi = _iv_mul(
                thermo.cl * math.log(tj_min), thermo.cl * math.log(tj_max), dr_lo, dr_hi
            )
            rhs_s_lo = ds0_lo - cl_ln_hi
            rhs_s_hi = ds0_hi - cl_ln_lo
            es_lo = saturation_vapor_pressure(tj_min, thermo)
            es_hi = saturation_vapor_pressure(tj_max, thermo)
            if es_hi >= pj:
                return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False
            pd_lo = pj - es_hi
            pd_hi = pj - es_lo
            dlnes_lo = min(dln_es_dT(tj_min, thermo), dln_es_dT(tj_max, thermo))
            dlnes_hi = max(dln_es_dT(tj_min, thermo), dln_es_dT(tj_max, thermo))
            lv_lo = min(latent_heat(tj_min, thermo), latent_heat(tj_max, thermo))
            lv_hi = max(latent_heat(tj_min, thermo), latent_heat(tj_max, thermo))
            rs_lo = thermo.eps * es_lo / pd_hi
            rs_hi = thermo.eps * es_hi / pd_lo
            cpv_s_lo, cpv_s_hi = _iv_mul(thermo.cpvmcl, thermo.cpvmcl, rs_lo, rs_hi)
            num_s_lo = cpv_s_lo + lv_lo * rs_lo * (pj / pd_hi) * dlnes_lo
            num_s_hi = cpv_s_hi + lv_hi * rs_hi * (pj / pd_lo) * dlnes_hi
            div_s_lo, div_s_hi = _iv_div_pos(num_s_lo, num_s_hi, tj_min, tj_max)
            dsdt_lo = (
                (thermo.cpd + r_hi * thermo.cl) / tj_max
                + (thermo.rd * es_lo / pd_hi) * dlnes_lo
                + div_s_lo
                - (lv_hi * rs_hi) / (tj_min * tj_min)
            )
            dsdt_hi = (
                (thermo.cpd + r_lo * thermo.cl) / tj_min
                + (thermo.rd * es_hi / pd_lo) * dlnes_hi
                + div_s_hi
                - (lv_lo * rs_lo) / (tj_max * tj_max)
            )
            if dsdt_lo <= 0.0:
                return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False
            ds_lo, ds_hi = _iv_div_pos(rhs_s_lo, rhs_s_hi, dsdt_lo, dsdt_hi)
            drvs_lo, drvs_hi = _iv_mul(
                rs_lo * (pj / pd_hi) * dlnes_lo,
                rs_hi * (pj / pd_lo) * dlnes_hi,
                ds_lo,
                ds_hi,
            )
            dtj_lo = min(dtj_lo, ds_lo)
            dtj_hi = max(dtj_hi, ds_hi)
            drv_lo = min(drv_lo, drvs_lo)
            drv_hi = max(drv_hi, drvs_hi)

    if pseudo_adiabatic:
        trho_lo = density_temperature(tj_min, rv_min, rv_min, thermo)
        trho_hi = density_temperature(tj_max, rv_max, rv_max, thermo)
        c1_lo = (1.0 + rv_min / thermo.eps) / (1.0 + rv_max)
        c1_hi = (1.0 + rv_max / thermo.eps) / (1.0 + rv_min)
        c2_lo = tj_min * (1.0 / thermo.eps - 1.0) / ((1.0 + rv_max) * (1.0 + rv_max))
        c2_hi = tj_max * (1.0 / thermo.eps - 1.0) / ((1.0 + rv_min) * (1.0 + rv_min))
        u1_lo, u1_hi = _iv_mul(c1_lo, c1_hi, dtj_lo, dtj_hi)
        u2_lo, u2_hi = _iv_mul(c2_lo, c2_hi, drv_lo, drv_hi)
        dtrho_lo, dtrho_hi = u1_lo + u2_lo, u1_hi + u2_hi
    else:
        trho_lo = tj_min * (1.0 + rv_min / thermo.eps) / (1.0 + r_lo)
        trho_hi = tj_max * (1.0 + rv_max / thermo.eps) / (1.0 + r_hi)
        n1_lo, n1_hi = _iv_mul(1.0 + rv_min / thermo.eps, 1.0 + rv_max / thermo.eps, dtj_lo, dtj_hi)
        n2_lo, n2_hi = _iv_mul(tj_min / thermo.eps, tj_max / thermo.eps, drv_lo, drv_hi)
        q1_lo, q1_hi = _iv_div_pos(n1_lo + n2_lo, n1_hi + n2_hi, 1.0 + r_hi, 1.0 + r_lo)
        q2_lo, q2_hi = _iv_mul(trho_lo / (1.0 + r_lo), trho_hi / (1.0 + r_hi), dr_lo, dr_hi)
        dtrho_lo = q1_lo - q2_hi
        dtrho_hi = q1_hi - q2_lo

    return tga, rga, tgb, rgb, trho_lo, trho_hi, dtrho_lo, dtrho_hi, True


@njit
def parcel_dcape_dtout_bounds_smooth(
    t_par: float,
    e_par: float,
    a: float,
    b: float,
    j_out_expected: int,
    status_expected: int,
    env: Environment,
    pseudo_adiabatic: bool,
    need_dtout: bool,
    thermo: ThermoConstants,
) -> tuple[float, float, float, float, float, float, float, float, bool]:
    """Enclose Clarke ``(CAPE, dCAPE/dp, T_out, dT_out/dp)`` across ``[a, b]``."""
    if a <= 0.0 or a <= e_par or saturation_vapor_pressure(t_par, thermo) >= a:
        return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False
    if status_expected == PARCEL_NO_BUOYANCY:
        _, cmax_chk, _, _, ok_chk = parcel_cape_and_tout_bounds(
            t_par, e_par, a, b, env, pseudo_adiabatic, False, thermo
        )
        if not ok_chk or cmax_chk > 0.0:
            return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False
        return 0.0, 0.0, 0.0, 0.0, env.T[0], env.T[0], 0.0, 0.0, True

    nlvl = len(env.p)
    jmin_a = nlvl
    jmin_b = nlvl
    for j in range(nlvl):
        if jmin_b == nlvl and env.p[j] <= b:
            jmin_b = j
        if jmin_a == nlvl and env.p[j] <= a:
            jmin_a = j
            break
    if jmin_a == nlvl:
        return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False

    j_stop = j_out_expected if j_out_expected >= 0 else (nlvl - 1)
    if jmin_b < jmin_a and j_stop <= jmin_a:
        return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False
    if jmin_b == jmin_a and j_stop < jmin_a:
        return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False

    ra = mixing_ratio(e_par, a, thermo)
    rb = mixing_ratio(e_par, b, thermo)
    es_tpar0 = saturation_vapor_pressure(t_par, thermo) if e_par > 0.0 else 1.0
    if e_par == 0.0:
        dra, drb = 0.0, 0.0
        phi0 = 0.0
        ds0_lo = -thermo.rd / a
        ds0_hi = -thermo.rd / b
    else:
        dra = -thermo.eps * e_par / ((a - e_par) * (a - e_par))
        drb = -thermo.eps * e_par / ((b - e_par) * (b - e_par))
        rh_l = min(1.0, e_par / es_tpar0)
        phi0 = (
            thermo.cl * math.log(t_par)
            + latent_heat(t_par, thermo) / t_par
            - thermo.rv * math.log(rh_l)
        )
        p_phi_lo, p_phi_hi = _iv_mul(phi0, phi0, dra, drb)
        ds0_lo = -thermo.rd / (a - e_par) + p_phi_lo
        ds0_hi = -thermo.rd / (b - e_par) + p_phi_hi

    sa = total_entropy(t_par, ra, a, thermo)
    sb = total_entropy(t_par, rb, b, thermo)
    log_a = math.log(a)
    log_b = math.log(b)

    tl_a, rvl_a, ok_la = equilibrate_parcel_launch(t_par, ra, a, sa, thermo)
    tl_b, rvl_b, ok_lb = equilibrate_parcel_launch(t_par, rb, b, sb, thermo)
    if not (ok_la and ok_lb):
        return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False

    if e_par <= es_tpar0 * (1.0 + 0.5e-14):
        dtl_lo, dtl_hi = 0.0, 0.0
        drvl_lo, drvl_hi = dra, drb
    elif e_par < es_tpar0 * (1.0 + 1.5e-14) or b - a > 50.0 or jmin_b < jmin_a:
        return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False
    else:
        tl_min0, tl_max0 = min(tl_a, tl_b), max(tl_a, tl_b)
        es_tl_lo = saturation_vapor_pressure(tl_min0, thermo)
        es_tl_hi = saturation_vapor_pressure(tl_max0, thermo)
        if es_tl_hi >= a:
            return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False
        pd_lo = a - es_tl_hi
        pd_hi = b - es_tl_lo
        lv_lo = min(latent_heat(tl_min0, thermo), latent_heat(tl_max0, thermo))
        lv_hi = max(latent_heat(tl_min0, thermo), latent_heat(tl_max0, thermo))
        dps_lo = -thermo.rd / pd_lo - lv_hi * thermo.eps * es_tl_hi / (tl_min0 * pd_lo * pd_lo)
        dps_hi = -thermo.rd / pd_hi - lv_lo * thermo.eps * es_tl_lo / (tl_max0 * pd_hi * pd_hi)
        cl_ln_lo, cl_ln_hi = _iv_mul(
            thermo.cl * math.log(tl_min0), thermo.cl * math.log(tl_max0), dra, drb
        )
        rhs_lo = ds0_lo - cl_ln_hi - dps_hi
        rhs_hi = ds0_hi - cl_ln_lo - dps_lo
        dlnes_lo = min(dln_es_dT(tl_min0, thermo), dln_es_dT(tl_max0, thermo))
        dlnes_hi = max(dln_es_dT(tl_min0, thermo), dln_es_dT(tl_max0, thermo))
        rs_lo = thermo.eps * es_tl_lo / pd_hi
        rs_hi = thermo.eps * es_tl_hi / pd_lo
        cpv_term_lo, cpv_term_hi = _iv_mul(thermo.cpvmcl, thermo.cpvmcl, rs_lo, rs_hi)
        num_t_lo = cpv_term_lo + lv_lo * rs_lo * (a / pd_hi) * dlnes_lo
        num_t_hi = cpv_term_hi + lv_hi * rs_hi * (b / pd_lo) * dlnes_hi
        div_t_lo, div_t_hi = _iv_div_pos(num_t_lo, num_t_hi, tl_min0, tl_max0)
        dsdt_min = (
            (thermo.cpd + rb * thermo.cl) / tl_max0
            + (thermo.rd * es_tl_lo / pd_hi) * dlnes_lo
            + div_t_lo
            - (lv_hi * rs_hi) / (tl_min0 * tl_min0)
        )
        dsdt_max = (
            (thermo.cpd + ra * thermo.cl) / tl_min0
            + (thermo.rd * es_tl_hi / pd_lo) * dlnes_hi
            + div_t_hi
            - (lv_lo * rs_lo) / (tl_max0 * tl_max0)
        )
        if dsdt_min <= 0.0:
            return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False
        dtl_lo, dtl_hi = _iv_div_pos(rhs_lo, rhs_hi, dsdt_min, dsdt_max)
        t1_lo, t1_hi = _iv_mul(
            rs_lo * (a / pd_hi) * dlnes_lo, rs_hi * (b / pd_lo) * dlnes_hi, dtl_lo, dtl_hi
        )
        drvl_lo = t1_lo - rs_hi / pd_lo
        drvl_hi = t1_hi - rs_lo / pd_hi

    tl_min, tl_max = min(tl_a, tl_b), max(tl_a, tl_b)
    rvl_min, rvl_max = min(rvl_a, rvl_b), max(rvl_a, rvl_b)
    if pseudo_adiabatic:
        trho_l_lo = density_temperature(tl_min, rvl_min, rvl_min, thermo)
        trho_l_hi = density_temperature(tl_max, rvl_max, rvl_max, thermo)
        c1_lo = (1.0 + rvl_min / thermo.eps) / (1.0 + rvl_max)
        c1_hi = (1.0 + rvl_max / thermo.eps) / (1.0 + rvl_min)
        c2_lo = tl_min * (1.0 / thermo.eps - 1.0) / ((1.0 + rvl_max) * (1.0 + rvl_max))
        c2_hi = tl_max * (1.0 / thermo.eps - 1.0) / ((1.0 + rvl_min) * (1.0 + rvl_min))
        u1_lo, u1_hi = _iv_mul(c1_lo, c1_hi, dtl_lo, dtl_hi)
        u2_lo, u2_hi = _iv_mul(c2_lo, c2_hi, drvl_lo, drvl_hi)
        dtrho_l_lo, dtrho_l_hi = u1_lo + u2_lo, u1_hi + u2_hi
    else:
        trho_l_lo = tl_min * (1.0 + rvl_min / thermo.eps) / (1.0 + ra)
        trho_l_hi = tl_max * (1.0 + rvl_max / thermo.eps) / (1.0 + rb)
        n1_lo, n1_hi = _iv_mul(
            1.0 + rvl_min / thermo.eps, 1.0 + rvl_max / thermo.eps, dtl_lo, dtl_hi
        )
        n2_lo, n2_hi = _iv_mul(tl_min / thermo.eps, tl_max / thermo.eps, drvl_lo, drvl_hi)
        q1_lo, q1_hi = _iv_div_pos(n1_lo + n2_lo, n1_hi + n2_hi, 1.0 + rb, 1.0 + ra)
        q2_lo, q2_hi = _iv_mul(trho_l_lo / (1.0 + ra), trho_l_hi / (1.0 + rb), dra, drb)
        dtrho_l_lo = q1_lo - q2_hi
        dtrho_l_hi = q1_hi - q2_lo

    kd = thermo.rd / thermo.cpd
    km_a = (thermo.rd + ra * thermo.rv) / (thermo.cpd + ra * thermo.cpv)
    km_b = (thermo.rd + rb * thermo.rv) / (thermo.cpd + rb * thermo.cpv)
    other_peak_max = 0.0

    if jmin_b == jmin_a:
        if jmin_a > 0:
            dl_env = env.log_p[jmin_a - 1] - env.log_p[jmin_a]
            slope_tv = (env.Tv[jmin_a - 1] - env.Tv[jmin_a]) / dl_env
            tva = env.Tv[jmin_a] + (log_a - env.log_p[jmin_a]) * slope_tv
            tvb = env.Tv[jmin_a] + (log_b - env.log_p[jmin_a]) * slope_tv
            tv_p_lo, tv_p_hi = min(tva, tvb), max(tva, tvb)
            dtv_p_lo = min(slope_tv / a, slope_tv / b)
            dtv_p_hi = max(slope_tv / a, slope_tv / b)
        else:
            tv_p_lo, tv_p_hi = env.Tv[0], env.Tv[0]
            dtv_p_lo, dtv_p_hi = 0.0, 0.0
        b_lo_min = trho_l_lo - tv_p_hi
        b_lo_max = trho_l_hi - tv_p_lo
        db_lo_min = dtrho_l_lo - dtv_p_hi
        db_lo_max = dtrho_l_hi - dtv_p_lo
        work_min, work_max = 0.0, 0.0
        dwork_min, dwork_max = 0.0, 0.0
        tp_a, rp_a, lp_a = tl_a, rvl_a, log_a
        tp_b, rp_b, lp_b = tl_b, rvl_b, log_b
        lp_lower_min, lp_lower_max = log_a, log_b
        start_j = jmin_a
    else:
        tp_a, rp_a, lp_a = tl_a, rvl_a, log_a
        tp_b, rp_b, lp_b = tl_b, rvl_b, log_b
        have_above = False
        w_ab_min, w_ab_max = 0.0, 0.0
        dw_ab_min, dw_ab_max = 0.0, 0.0
        b_prev_lo, b_prev_hi = 0.0, 0.0
        db_prev_lo, db_prev_hi = 0.0, 0.0

        for m in range(jmin_b, jmin_a + 1):
            pm = env.p[m]
            lpm = env.log_p[m]
            p_cell_lo = a if m == jmin_a else pm
            p_cell_hi = b if m == jmin_b else env.p[m - 1]

            if m == jmin_a:
                p_lo_m, log_plo_m, r_lo_m, dr_lo_m, s_lo_m, ds0_lo_m, km_lo_m = (
                    a,
                    log_a,
                    ra,
                    dra,
                    sa,
                    ds0_lo,
                    km_a,
                )
                tp_lo_m, rp_lo_m, lp_lo_m = tl_a, rvl_a, log_a
            else:
                p_lo_m = pm
                log_plo_m = lpm
                r_lo_m = mixing_ratio(e_par, pm, thermo)
                dr_lo_m = (
                    -thermo.eps * e_par / ((pm - e_par) * (pm - e_par)) if e_par > 0.0 else 0.0
                )
                if e_par == 0.0:
                    ds0_lo_m = -thermo.rd / pm
                else:
                    p_phi_m_lo, _ = _iv_mul(phi0, phi0, dr_lo_m, drb)
                    ds0_lo_m = -thermo.rd / (pm - e_par) + p_phi_m_lo
                s_lo_m = total_entropy(t_par, r_lo_m, pm, thermo)
                km_lo_m = (thermo.rd + r_lo_m * thermo.rv) / (thermo.cpd + r_lo_m * thermo.cpv)
                tl_pm, rvl_pm, ok_pm = equilibrate_parcel_launch(t_par, r_lo_m, pm, s_lo_m, thermo)
                if not ok_pm:
                    return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False
                tp_lo_m, rp_lo_m, lp_lo_m = tl_pm, rvl_pm, lpm

            tga_m, rga_m, tgb_m, rgb_m, trho_m_lo, trho_m_hi, dtrho_m_lo, dtrho_m_hi, ok_lv = (
                _level_state_and_deriv_bounds(
                    pm,
                    lpm,
                    t_par,
                    e_par,
                    es_tpar0,
                    p_lo_m,
                    log_plo_m,
                    r_lo_m,
                    dr_lo_m,
                    s_lo_m,
                    ds0_lo_m,
                    km_lo_m,
                    tp_lo_m,
                    rp_lo_m,
                    lp_lo_m,
                    b,
                    log_b,
                    rb,
                    drb,
                    sb,
                    ds0_hi,
                    km_b,
                    tp_b,
                    rp_b,
                    lp_b,
                    kd,
                    pseudo_adiabatic,
                    thermo,
                )
            )
            if not ok_lv:
                return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False
            tp_b, rp_b, lp_b = tgb_m, rgb_m, lpm
            if m == jmin_a:
                tp_a, rp_a, lp_a = tga_m, rga_m, lpm

            bm_lo = trho_m_lo - env.Tv[m]
            bm_hi = trho_m_hi - env.Tv[m]
            dbm_lo = dtrho_m_lo
            dbm_hi = dtrho_m_hi

            if have_above:
                dl_full = env.log_p[m - 1] - lpm
                if b_prev_hi > 0.0 and bm_lo <= 0.0:
                    pk_c = w_ab_max + 0.5 * thermo.rd * dl_full * (
                        (b_prev_hi * b_prev_hi / (b_prev_hi - bm_hi)) if bm_hi <= 0.0 else b_prev_hi
                    )
                    if pk_c > other_peak_max:
                        other_peak_max = pk_c
                w_ab_min += 0.5 * thermo.rd * dl_full * (b_prev_lo + bm_lo)
                w_ab_max += 0.5 * thermo.rd * dl_full * (b_prev_hi + bm_hi)
                dw_ab_min += 0.5 * thermo.rd * dl_full * (db_prev_lo + dbm_lo)
                dw_ab_max += 0.5 * thermo.rd * dl_full * (db_prev_hi + dbm_hi)

            if p_cell_hi > p_cell_lo:
                if m > 0:
                    dl_e = env.log_p[m - 1] - lpm
                    sl_tv = (env.Tv[m - 1] - env.Tv[m]) / dl_e
                    tv1 = env.Tv[m] + (math.log(p_cell_lo) - lpm) * sl_tv
                    tv2 = env.Tv[m] + (math.log(p_cell_hi) - lpm) * sl_tv
                    tv_c_lo, tv_c_hi = min(tv1, tv2), max(tv1, tv2)
                    dtv_c_lo = min(sl_tv / p_cell_lo, sl_tv / p_cell_hi)
                    dtv_c_hi = max(sl_tv / p_cell_lo, sl_tv / p_cell_hi)
                else:
                    tv_c_lo, tv_c_hi = env.Tv[0], env.Tv[0]
                    dtv_c_lo, dtv_c_hi = 0.0, 0.0

                rc_lo = mixing_ratio(e_par, p_cell_hi, thermo)
                rc_hi = mixing_ratio(e_par, p_cell_lo, thermo)
                tl_c_lo = density_temperature(t_par, rc_lo, rc_lo, thermo)
                tl_c_hi = density_temperature(t_par, rc_hi, rc_hi, thermo)
                bl_c_lo = tl_c_lo - tv_c_hi
                bl_c_hi = tl_c_hi - tv_c_lo
                dbl_c_lo = dtrho_l_lo - dtv_c_hi
                dbl_c_hi = dtrho_l_hi - dtv_c_lo

                d_c_min = math.log(p_cell_lo) - lpm
                d_c_max = math.log(p_cell_hi) - lpm
                bs_c_lo = bl_c_lo + bm_lo
                bs_c_hi = bl_c_hi + bm_hi
                dbs_c_lo = dbl_c_lo + dbm_lo
                dbs_c_hi = dbl_c_hi + dbm_hi

                wc_lo, wc_hi = _iv_mul(
                    0.5 * thermo.rd * d_c_min, 0.5 * thermo.rd * d_c_max, bs_c_lo, bs_c_hi
                )
                dwc1_lo, dwc1_hi = _iv_mul(
                    0.5 * thermo.rd * d_c_min, 0.5 * thermo.rd * d_c_max, dbs_c_lo, dbs_c_hi
                )
                dwc2_lo, dwc2_hi = _iv_mul(
                    0.5 * thermo.rd / p_cell_hi, 0.5 * thermo.rd / p_cell_lo, bs_c_lo, bs_c_hi
                )
                dwc_lo = dwc1_lo + dwc2_lo
                dwc_hi = dwc1_hi + dwc2_hi

                if bl_c_hi > 0.0 and bm_lo <= 0.0:
                    pk_c0 = (
                        0.5
                        * thermo.rd
                        * d_c_max
                        * ((bl_c_hi * bl_c_hi / (bl_c_hi - bm_hi)) if bm_hi <= 0.0 else bl_c_hi)
                    )
                    if pk_c0 > other_peak_max:
                        other_peak_max = pk_c0

                if not have_above:
                    w_ab_min, w_ab_max = wc_lo, wc_hi
                    dw_ab_min, dw_ab_max = dwc_lo, dwc_hi
                    have_above = True
                else:
                    w_ab_min = min(w_ab_min, wc_lo)
                    w_ab_max = max(w_ab_max, wc_hi)
                    dw_ab_min = min(dw_ab_min, dwc_lo)
                    dw_ab_max = max(dw_ab_max, dwc_hi)

            b_prev_lo, b_prev_hi = bm_lo, bm_hi
            db_prev_lo, db_prev_hi = dbm_lo, dbm_hi

        work_min, work_max = w_ab_min, w_ab_max
        dwork_min, dwork_max = dw_ab_min, dw_ab_max
        b_lo_min, b_lo_max = b_prev_lo, b_prev_hi
        db_lo_min, db_lo_max = db_prev_lo, db_prev_hi
        lp_lower_min, lp_lower_max = env.log_p[jmin_a], env.log_p[jmin_a]
        start_j = jmin_a + 1

    cape_lo, cape_hi = 0.0, 0.0
    dcape_lo, dcape_hi = 0.0, 0.0
    tout_lo, tout_hi = 0.0, 0.0
    dtout_lo, dtout_hi = 0.0, 0.0
    got_stop = False

    for j in range(start_j, nlvl):
        pj = env.p[j]
        lpj = env.log_p[j]
        d_min = lp_lower_min - lpj
        d_max = lp_lower_max - lpj
        is_first_layer = (j == jmin_a) and (jmin_b == jmin_a)

        if j > j_stop:
            tga, rga, oka = step_parcel_level(
                pj, lpj, t_par, ra, a, log_a, sa, kd, km_a, tp_a, rp_a, lp_a, thermo
            )
            tgb, rgb, okb = step_parcel_level(
                pj, lpj, t_par, rb, b, log_b, sb, kd, km_b, tp_b, rp_b, lp_b, thermo
            )
            if not (oka and okb):
                return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False
            tp_a, rp_a, lp_a = tga, rga, lpj
            tp_b, rp_b, lp_b = tgb, rgb, lpj
            tj_min, tj_max = min(tga, tgb), max(tga, tgb)
            rv_min, rv_max = min(rga, rgb), max(rga, rgb)
            if pseudo_adiabatic:
                trho_lo = density_temperature(tj_min, rv_min, rv_min, thermo)
                trho_hi = density_temperature(tj_max, rv_max, rv_max, thermo)
            else:
                trho_lo = tj_min * (1.0 + rv_min / thermo.eps) / (1.0 + ra)
                trho_hi = tj_max * (1.0 + rv_max / thermo.eps) / (1.0 + rb)
            b_up_min = trho_lo - env.Tv[j]
            b_up_max = trho_hi - env.Tv[j]
            if b_lo_max > 0.0 and b_up_min <= 0.0:
                if b_up_max <= 0.0:
                    f_cand = b_lo_max / (b_lo_max - b_up_max)
                    pk_cand = work_max + 0.5 * thermo.rd * d_max * f_cand * b_lo_max
                else:
                    pk_cand = work_max + 0.5 * thermo.rd * d_max * b_lo_max
                if pk_cand > other_peak_max:
                    other_peak_max = pk_cand
            _, w_step_hi = _iv_mul(
                0.5 * thermo.rd * d_min,
                0.5 * thermo.rd * d_max,
                b_lo_min + b_up_min,
                b_lo_max + b_up_max,
            )
            work_max += w_step_hi
            if j == nlvl - 1 and b_up_max > 0.0 and work_max > other_peak_max:
                other_peak_max = work_max
            b_lo_min, b_lo_max = b_up_min, b_up_max
            lp_lower_min, lp_lower_max = lpj, lpj
            continue

        if is_first_layer and (pj == a or pj == b):
            return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False

        tga, rga, tgb, rgb, trho_lo, trho_hi, db_up_min, db_up_max, ok_lv = (
            _level_state_and_deriv_bounds(
                pj,
                lpj,
                t_par,
                e_par,
                es_tpar0,
                a,
                log_a,
                ra,
                dra,
                sa,
                ds0_lo,
                km_a,
                tp_a,
                rp_a,
                lp_a,
                b,
                log_b,
                rb,
                drb,
                sb,
                ds0_hi,
                km_b,
                tp_b,
                rp_b,
                lp_b,
                kd,
                pseudo_adiabatic,
                thermo,
            )
        )
        if not ok_lv:
            return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False
        tp_a, rp_a, lp_a = tga, rga, lpj
        tp_b, rp_b, lp_b = tgb, rgb, lpj

        b_up_min = trho_lo - env.Tv[j]
        b_up_max = trho_hi - env.Tv[j]

        if j == j_stop and status_expected == 0:
            if b_lo_min <= 0.0 or b_up_max > 0.0:
                return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False
            f_lo = b_lo_min / (b_lo_min - b_up_min)
            f_hi = b_lo_max / (b_lo_max - b_up_max)
            fb_lo, fb_hi = _iv_mul(f_lo, f_hi, b_lo_min, b_lo_max)
            add_lo, add_hi = _iv_mul(0.5 * thermo.rd * d_min, 0.5 * thermo.rd * d_max, fb_lo, fb_hi)
            cape_lo = work_min + add_lo
            cape_hi = work_max + add_hi
            if cape_lo <= 0.0:
                return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False

            w1_lo = f_lo * (2.0 - f_lo)
            w1_hi = f_hi * (2.0 - f_hi)
            z1_lo, z1_hi = _iv_mul(w1_lo, w1_hi, db_lo_min, db_lo_max)
            z2_lo, z2_hi = _iv_mul(f_lo * f_lo, f_hi * f_hi, db_up_min, db_up_max)
            dz_lo, dz_hi = z1_lo + z2_lo, z1_hi + z2_hi
            t_dz_lo, t_dz_hi = _iv_mul(
                0.5 * thermo.rd * d_min, 0.5 * thermo.rd * d_max, dz_lo, dz_hi
            )
            if is_first_layer:
                t_dp_lo, t_dp_hi = _iv_mul(0.5 * thermo.rd / b, 0.5 * thermo.rd / a, fb_lo, fb_hi)
            else:
                t_dp_lo, t_dp_hi = 0.0, 0.0
            dcape_lo = dwork_min + t_dz_lo + t_dp_lo
            dcape_hi = dwork_max + t_dz_hi + t_dp_hi

            if need_dtout:
                if is_first_layer and jmin_a > 0:
                    dl_e = env.log_p[jmin_a - 1] - env.log_p[jmin_a]
                    sl_t = (env.T[jmin_a - 1] - env.T[jmin_a]) / dl_e
                    tla = env.T[jmin_a] + (log_a - env.log_p[jmin_a]) * sl_t
                    tlb = env.T[jmin_a] + (log_b - env.log_p[jmin_a]) * sl_t
                    t_low_lo, t_low_hi = min(tla, tlb), max(tla, tlb)
                    dt_low_lo, dt_low_hi = min(sl_t / a, sl_t / b), max(sl_t / a, sl_t / b)
                else:
                    t_prev_e = env.T[j - 1] if j > 0 else env.T[j]
                    t_low_lo, t_low_hi = t_prev_e, t_prev_e
                    dt_low_lo, dt_low_hi = 0.0, 0.0

                m1_lo, m1_hi = _iv_mul(db_lo_min, db_lo_max, -b_up_max, -b_up_min)
                m2_lo, m2_hi = _iv_mul(b_lo_min, b_lo_max, db_up_min, db_up_max)
                den_f_lo = (b_lo_min - b_up_max) * (b_lo_min - b_up_max)
                den_f_hi = (b_lo_max - b_up_min) * (b_lo_max - b_up_min)
                df_lo, df_hi = _iv_div_pos(m1_lo + m2_lo, m1_hi + m2_hi, den_f_lo, den_f_hi)

                tout_lo = min(
                    (1.0 - f_lo) * t_low_lo + f_lo * env.T[j],
                    (1.0 - f_hi) * t_low_lo + f_hi * env.T[j],
                )
                tout_hi = max(
                    (1.0 - f_lo) * t_low_hi + f_lo * env.T[j],
                    (1.0 - f_hi) * t_low_hi + f_hi * env.T[j],
                )

                dta1_lo, dta1_hi = _iv_mul(1.0 - f_hi, 1.0 - f_lo, dt_low_lo, dt_low_hi)
                dta2_lo, dta2_hi = _iv_mul(env.T[j] - t_low_hi, env.T[j] - t_low_lo, df_lo, df_hi)
                dtout_lo = dta1_lo + dta2_lo
                dtout_hi = dta1_hi + dta2_hi

            got_stop = True
        elif b_lo_max > 0.0 and b_up_min <= 0.0:
            if b_up_max <= 0.0:
                f_cand = b_lo_max / (b_lo_max - b_up_max)
                pk_cand = work_max + 0.5 * thermo.rd * d_max * f_cand * b_lo_max
            else:
                pk_cand = work_max + 0.5 * thermo.rd * d_max * b_lo_max
            if pk_cand > other_peak_max:
                other_peak_max = pk_cand

        bsum_lo = b_lo_min + b_up_min
        bsum_hi = b_lo_max + b_up_max
        dbsum_lo = db_lo_min + db_up_min
        dbsum_hi = db_lo_max + db_up_max

        w_step_lo, w_step_hi = _iv_mul(
            0.5 * thermo.rd * d_min, 0.5 * thermo.rd * d_max, bsum_lo, bsum_hi
        )
        work_min += w_step_lo
        work_max += w_step_hi

        dw_step_lo, dw_step_hi = _iv_mul(
            0.5 * thermo.rd * d_min, 0.5 * thermo.rd * d_max, dbsum_lo, dbsum_hi
        )
        if is_first_layer:
            dp_step_lo, dp_step_hi = _iv_mul(
                0.5 * thermo.rd / b, 0.5 * thermo.rd / a, bsum_lo, bsum_hi
            )
            dwork_min += dw_step_lo + dp_step_lo
            dwork_max += dw_step_hi + dp_step_hi
        else:
            dwork_min += dw_step_lo
            dwork_max += dw_step_hi

        if (
            j == nlvl - 1
            and status_expected != PARCEL_TOP_TRUNCATED
            and b_up_max > 0.0
            and work_max > other_peak_max
        ):
            other_peak_max = work_max

        b_lo_min, b_lo_max = b_up_min, b_up_max
        db_lo_min, db_lo_max = db_up_min, db_up_max
        lp_lower_min, lp_lower_max = lpj, lpj

    if status_expected == 0:
        if not got_stop or other_peak_max >= cape_lo:
            return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False
        return cape_lo, cape_hi, dcape_lo, dcape_hi, tout_lo, tout_hi, dtout_lo, dtout_hi, True

    if b_lo_min <= 0.0 or work_min <= 0.0 or other_peak_max >= work_min:
        return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False
    return (
        work_min,
        work_max,
        dwork_min,
        dwork_max,
        env.T[nlvl - 1],
        env.T[nlvl - 1],
        0.0,
        0.0,
        True,
    )


@njit
def exact_dg_dp_bounds_smooth(
    a: float, sa: RmwState, b: float, sb: RmwState, ctx: ColumnContext
) -> tuple[float, float, bool]:
    """Enclose ``[dg_min, dg_max]`` of ``G'(p)`` on a certified ``C^1`` cell ``[a, b]``."""
    if not _same_smooth_regime(sa, sb):
        return 0.0, 0.0, False
    env = ctx.env
    thermo = ctx.thermo
    p_cap = env.p[0] if math.isinf(ctx.opts.p_launch_cap) else ctx.opts.p_launch_cap
    if a >= p_cap:
        return 0.0, 0.0, True
    if b > p_cap:
        return 0.0, 0.0, False

    cs_lo, cs_hi, dcs_lo, dcs_hi, to_lo, to_hi, dto_lo, dto_hi, ok_s = (
        parcel_dcape_dtout_bounds_smooth(
            ctx.sst,
            ctx.es_sst,
            a,
            b,
            sa.j_outflow,
            sa.outflow_status,
            env,
            ctx.opts.pseudo_adiabatic,
            ctx.opts.dissipative_heating,
            thermo,
        )
    )
    if not ok_s:
        return 0.0, 0.0, False

    cm_lo, cm_hi, dcm_lo, dcm_hi, _, _, _, _, ok_m = parcel_dcape_dtout_bounds_smooth(
        env.T[0],
        ctx.ev_surface,
        a,
        b,
        sa.j_outflow_m,
        sa.outflow_status_m,
        env,
        ctx.opts.pseudo_adiabatic,
        False,
        thermo,
    )
    if not ok_m:
        return 0.0, 0.0, False

    if not ctx.opts.dissipative_heating:
        al_lo, al_hi = 0.5 * ctx.opts.ck_cd, 0.5 * ctx.opts.ck_cd
        dal_lo, dal_hi = 0.0, 0.0
    else:
        al_lo = 0.5 * ctx.opts.ck_cd * (ctx.sst / to_hi)
        al_hi = 0.5 * ctx.opts.ck_cd * (ctx.sst / to_lo)
        c_dal_lo = -0.5 * ctx.opts.ck_cd * ctx.sst / (to_lo * to_lo)
        c_dal_hi = -0.5 * ctx.opts.ck_cd * ctx.sst / (to_hi * to_hi)
        dal_lo, dal_hi = _iv_mul(c_dal_lo, c_dal_hi, dto_lo, dto_hi)

    cat_lo = math.inf
    cat_hi = -math.inf
    for al in (al_lo, al_hi):
        c1 = al * cs_lo + (1.0 - al) * (cm_lo if al <= 1.0 else cm_hi) - ctx.cape_ambient
        c2 = al * cs_hi + (1.0 - al) * (cm_hi if al <= 1.0 else cm_lo) - ctx.cape_ambient
        cat_lo = min(cat_lo, c1)
        cat_hi = max(cat_hi, c2)

    if cat_hi <= 0.0:
        return 0.0, 0.0, True
    if cat_lo <= 0.0:
        return 0.0, 0.0, False

    t1_lo, t1_hi = _iv_mul(al_lo, al_hi, dcs_lo, dcs_hi)
    t2_lo, t2_hi = _iv_mul(1.0 - al_hi, 1.0 - al_lo, dcm_lo, dcm_hi)
    t3_lo, t3_hi = _iv_mul(dal_lo, dal_hi, cs_lo - cm_hi, cs_hi - cm_lo)
    dcat_lo = t1_lo + t2_lo + t3_lo
    dcat_hi = t1_hi + t2_hi + t3_hi

    tvs_lo, tvs_hi = sb.tv_surface, sa.tv_surface
    om_e = (1.0 - thermo.eps) * ctx.es_sst
    dtvs_lo = -0.5 * ctx.sst * om_e / ((a - om_e) * (a - om_e))
    dtvs_hi = -0.5 * ctx.sst * om_e / ((b - om_e) * (b - om_e))

    exp_lo = -cat_hi / (thermo.rd * tvs_lo)
    exp_hi = -cat_lo / (thermo.rd * tvs_hi)
    g_lo = 0.0 if exp_lo < -700.0 else ctx.p_msl * math.exp(exp_lo)
    g_hi = 0.0 if exp_hi < -700.0 else ctx.p_msl * math.exp(exp_hi)

    ct_lo, ct_hi = _iv_div_pos(cat_lo, cat_hi, tvs_lo, tvs_hi)
    m_dtv_lo, m_dtv_hi = _iv_mul(ct_lo, ct_hi, dtvs_lo, dtvs_hi)
    br_lo = -dcat_hi + m_dtv_lo
    br_hi = -dcat_lo + m_dtv_hi

    fac_lo, fac_hi = _iv_div_pos(g_lo, g_hi, thermo.rd * tvs_lo, thermo.rd * tvs_hi)
    dg_lo, dg_hi = _iv_mul(fac_lo, fac_hi, br_lo, br_hi)
    pad = _DG_BOUND_REL_PAD * (1.0 + max(abs(dg_lo), abs(dg_hi)))
    return dg_lo - pad, dg_hi + pad, True


@njit
def _find_split_point(a: float, b: float, sa: RmwState, sb: RmwState, ctx: ColumnContext) -> float:
    """Choose an ``O(1)`` balanced split point in ``[a + 0.25*(b-a), b - 0.25*(b-a)]``."""
    p_cap = ctx.env.p[0] if math.isinf(ctx.opts.p_launch_cap) else ctx.opts.p_launch_cap
    mid = 0.5 * (a + b)
    margin = _SPLIT_MARGIN_FRAC * (b - a)
    if a + margin <= p_cap <= b - margin:
        return p_cap
    best_p = -1.0
    best_d = math.inf
    for j_cand in (sa.j_outflow - 1, sb.j_outflow - 1, sa.j_outflow_m - 1, sb.j_outflow_m - 1):
        if 0 <= j_cand < len(ctx.env.p):
            pj = ctx.env.p[j_cand]
            if a + margin <= pj <= b - margin:
                d = abs(pj - mid)
                if d < best_d:
                    best_d = d
                    best_p = pj
    if best_p > 0.0:
        return best_p
    return mid


@njit
def interval_newton_search(
    p_lo: float,
    f_lo_in: float,
    s_lo_in: RmwState,
    has_lo_in: bool,
    p_hi: float,
    f_hi_in: float,
    s_hi_in: RmwState,
    want_highest: bool,
    exclude_above: float,
    ctx: ColumnContext,
) -> tuple[bool, RefinedRoot, int]:
    """Certified Tarski + Hansen-Moore interval-Newton equilibrium solver on ``[p_lo, p_hi]``.

    Isolates the highest (``want_highest=True``) or lowest (``want_highest=False``) generalized
    ``[+, -]`` equilibrium ``r_* in [p_lo, p_hi]`` with ``r_* <= exclude_above``, or proves
    non-existence up to ``_CERT_LEAF_TOL_PA`` with zero heuristic gates and zero unimodality
    assumptions.
    """
    evals = 0
    dummy_root = RefinedRoot(0, p_hi, f_hi_in, s_hi_in, s_hi_in, False, 0)
    if p_hi <= p_lo + _CERT_LEAF_TOL_PA or exclude_above <= p_lo:
        return False, dummy_root, 0

    # 1. Exact analytical reduction above p_cap = min(p_launch_cap, env.p[0]):
    #    For all p >= p_cap, G(p) == G(p_hi) is constant (F'(p) == -1).
    p_cap = ctx.env.p[0] if math.isinf(ctx.opts.p_launch_cap) else ctx.opts.p_launch_cap
    b_cur, fb_cur, sb_cur = p_hi, f_hi_in, s_hi_in
    if b_cur > p_cap and p_cap >= p_lo:
        g_hi_const = fb_cur + b_cur
        if p_cap <= g_hi_const <= min(b_cur, exclude_above) and want_highest:
            return True, RefinedRoot(0, g_hi_const, 0.0, sb_cur, sb_cur, False, 0), evals
        if not (p_cap <= g_hi_const <= min(b_cur, exclude_above)):
            b_cur = p_cap
            fb_cur = g_hi_const - p_cap
            if b_cur <= p_lo + _CERT_LEAF_TOL_PA:
                return False, dummy_root, evals

    a_cur = p_lo
    has_a = has_lo_in
    fa_cur = f_lo_in
    sa_cur = s_lo_in
    has_b = True

    # 2. Immediate zero-evaluation C^1 slope check when both endpoints are already evaluated.
    if has_a and has_b:
        dgi_lo, dgi_hi, ok_di = exact_dg_dp_bounds_smooth(a_cur, sa_cur, b_cur, sb_cur, ctx)
        if ok_di:
            dfi_lo = dgi_lo - 1.0
            dfi_hi = dgi_hi - 1.0
            if dfi_hi < 0.0:
                if fa_cur < 0.0:
                    return False, dummy_root, evals
                if fb_cur >= 0.0:
                    if fb_cur == 0.0 and b_cur <= exclude_above:
                        return True, RefinedRoot(0, b_cur, fb_cur, sb_cur, sa_cur, False, 0), evals
                    return False, dummy_root, evals
                if b_cur > exclude_above and fb_cur + (-dfi_hi) * (b_cur - exclude_above) > 0.0:
                    return False, dummy_root, evals
                r_smi = _refine_eyewall_root(
                    Bracket(True, 0, a_cur, fa_cur, sa_cur, b_cur, fb_cur, sb_cur, 0), ctx
                )
                evals += r_smi.evals
                if r_smi.err != 0:
                    return False, r_smi, evals
                if r_smi.p_rmw <= exclude_above:
                    return True, r_smi, evals
                return False, dummy_root, evals
            if dfi_lo > 0.0:
                return False, dummy_root, evals

    # 3. Unconditional Tarski fixed-point contraction [a, b] <- [max(a, G_min), min(b, G_max)].
    for _ in range(_TARSKI_MAX_ITERS):
        if b_cur - a_cur <= _CERT_LEAF_TOL_PA or a_cur > exclude_above:
            return False, dummy_root, evals
        if b_cur <= p_cap and (b_cur - a_cur) <= _TARSKI_STOP_WIDTH_PA:
            break

        if b_cur > _TARSKI_SUBWIN_WIDE * a_cur:
            b_sub2 = _TARSKI_SUBWIN_WIDE * a_cur
            gm_sub2, ok_sub2 = fast_g_lower_bound(a_cur, b_sub2, ctx)
            if ok_sub2 and gm_sub2 > b_sub2:
                a_cur = b_sub2
                has_a = False
                continue
        if b_cur > _TARSKI_SUBWIN_NARROW * a_cur:
            b_sub = _TARSKI_SUBWIN_NARROW * a_cur
            gm_sub, ok_sub = fast_g_lower_bound(a_cur, b_sub, ctx)
            if ok_sub and gm_sub > b_sub:
                a_cur = b_sub
                has_a = False
                continue

        if fb_cur >= -1e-4:
            gm_fast, ok_fast = fast_g_lower_bound(a_cur, b_cur, ctx)
            if ok_fast:
                if gm_fast > b_cur or gm_fast > exclude_above:
                    return False, dummy_root, evals
                if gm_fast - a_cur > max(
                    _TARSKI_MIN_STEP_PA, _TARSKI_MIN_STEP_FRAC * (b_cur - a_cur)
                ):
                    a_cur = gm_fast
                    has_a = False
                    continue

        gm_lo, gm_hi, ok_gm = exact_g_interval_bounds(a_cur, b_cur, ctx)
        if not ok_gm:
            evals += 1
            fa_err, sa_err = _eval_ctx_residual(a_cur, ctx)
            if not sa_err.ok:
                return (
                    False,
                    RefinedRoot(sa_err.failure_status, a_cur, fa_err, sa_err, sb_cur, False, 0),
                    evals,
                )
            evals += 1
            fb_err, sb_err = _eval_ctx_residual(b_cur, ctx)
            if not sb_err.ok:
                return (
                    False,
                    RefinedRoot(sb_err.failure_status, b_cur, fb_err, sa_err, sb_err, False, 0),
                    evals,
                )
            return (
                False,
                RefinedRoot(STATUS_SOLVER_NONCONVERGENCE, a_cur, fa_err, sa_err, sb_err, False, 0),
                evals,
            )
        na = max(a_cur, gm_lo)
        nb = min(b_cur, gm_hi)
        if na > nb or na > exclude_above:
            return False, dummy_root, evals
        da = na - a_cur
        db = b_cur - nb
        span = b_cur - a_cur
        min_step = max(_TARSKI_MIN_STEP_PA, _TARSKI_MIN_STEP_FRAC * span)
        if da <= min_step and db <= min_step:
            break
        if da > 0.0:
            a_cur = na
            has_a = False
        if db > 0.0:
            b_cur = nb
            has_b = False

    if b_cur - a_cur <= _CERT_LEAF_TOL_PA or a_cur > exclude_above:
        return False, dummy_root, evals

    if not has_a:
        evals += 1
        fa_cur, sa_cur = _eval_ctx_residual(a_cur, ctx)
        if not sa_cur.ok:
            return (
                False,
                RefinedRoot(sa_cur.failure_status, a_cur, fa_cur, sa_cur, sb_cur, False, 0),
                evals,
            )
    if not has_b:
        evals += 1
        fb_cur, sb_cur = _eval_ctx_residual(b_cur, ctx)
        if not sb_cur.ok:
            return (
                False,
                RefinedRoot(sb_cur.failure_status, b_cur, fb_cur, sa_cur, sb_cur, False, 0),
                evals,
            )

    # 4. Allocation-free fast return when post-Tarski collar is a single C^1 monotone cell.
    dg0_lo, dg0_hi, ok_d0 = exact_dg_dp_bounds_smooth(a_cur, sa_cur, b_cur, sb_cur, ctx)
    if ok_d0:
        df0_lo = dg0_lo - 1.0
        df0_hi = dg0_hi - 1.0
        if df0_hi < 0.0:
            if fa_cur < 0.0:
                return False, dummy_root, evals
            if fb_cur >= 0.0:
                if fb_cur == 0.0 and b_cur <= exclude_above:
                    return True, RefinedRoot(0, b_cur, fb_cur, sb_cur, sa_cur, False, 0), evals
                return False, dummy_root, evals
            if b_cur > exclude_above and fb_cur + (-df0_hi) * (b_cur - exclude_above) > 0.0:
                return False, dummy_root, evals
            r_sm0 = _refine_eyewall_root(
                Bracket(True, 0, a_cur, fa_cur, sa_cur, b_cur, fb_cur, sb_cur, 0), ctx
            )
            evals += r_sm0.evals
            if r_sm0.err != 0:
                return False, r_sm0, evals
            if r_sm0.p_rmw <= exclude_above:
                return True, r_sm0, evals
            return False, dummy_root, evals
        if df0_lo > 0.0:
            return False, dummy_root, evals

    # 5. General Hansen-Moore interval-Newton + Tarski subdivision stack (depth <= 75 < 128).
    cap = _BNB_STACK_CAPACITY
    stk_a = np.empty(cap, dtype=np.float64)
    stk_fa = np.empty(cap, dtype=np.float64)
    stk_b = np.empty(cap, dtype=np.float64)
    stk_fb = np.empty(cap, dtype=np.float64)
    stk_sa = [sb_cur for _ in range(cap)]
    stk_sb = [sb_cur for _ in range(cap)]

    stk_a[0], stk_fa[0], stk_sa[0] = a_cur, fa_cur, sa_cur
    stk_b[0], stk_fb[0], stk_sb[0] = b_cur, fb_cur, sb_cur
    sp = 1

    while sp > 0:
        sp -= 1
        a, fa, sa = stk_a[sp], stk_fa[sp], stk_sa[sp]
        b, fb, sb = stk_b[sp], stk_fb[sp], stk_sb[sp]

        if b - a <= _CERT_LEAF_TOL_PA or a > exclude_above:
            if fa >= 0.0 > fb and a <= exclude_above:
                r_leaf = _refine_eyewall_root(Bracket(True, 0, a, fa, sa, b, fb, sb, 0), ctx)
                evals += r_leaf.evals
                if r_leaf.err != 0:
                    return False, r_leaf, evals
                if r_leaf.p_rmw <= exclude_above:
                    return True, r_leaf, evals
            continue

        dg_lo, dg_hi, ok_d = exact_dg_dp_bounds_smooth(a, sa, b, sb, ctx)
        if ok_d:
            df_lo = dg_lo - 1.0
            df_hi = dg_hi - 1.0
            if df_hi < 0.0:
                if fa < 0.0:
                    continue
                if fb >= 0.0:
                    if fb == 0.0 and b <= exclude_above:
                        return True, RefinedRoot(0, b, fb, sb, sa, False, 0), evals
                    continue
                if b > exclude_above and fb + (-df_hi) * (b - exclude_above) > 0.0:
                    continue
                r_sm = _refine_eyewall_root(Bracket(True, 0, a, fa, sa, b, fb, sb, 0), ctx)
                evals += r_sm.evals
                if r_sm.err != 0:
                    return False, r_sm, evals
                if r_sm.p_rmw <= exclude_above:
                    return True, r_sm, evals
                continue

            if df_lo > 0.0:
                continue

            # Two-sided Mean-Value / Hansen-Moore linear cone intersection pruning:
            if fa < 0.0 and fb < 0.0 and df_hi > 0.0 and df_lo < 0.0:
                f_cone_max = (df_hi * fb - df_lo * fa + df_hi * (-df_lo) * (b - a)) / (
                    df_hi - df_lo
                )
                if f_cone_max < 0.0:
                    continue
            if fa > 0.0 and fb >= 0.0 and df_hi > 0.0 and df_lo < 0.0:
                f_cone_min = (df_hi * fa - df_lo * fb - df_hi * (-df_lo) * (b - a)) / (
                    df_hi - df_lo
                )
                if f_cone_min > 0.0:
                    continue

        if not ok_d and b - a > 5.0:
            gm_lo, gm_hi, ok_gm = exact_g_interval_bounds(a, b, ctx)
            if not ok_gm:
                return (
                    False,
                    RefinedRoot(STATUS_SOLVER_NONCONVERGENCE, a, fa, sa, sb, False, 0),
                    evals,
                )
            new_a = max(a, gm_lo)
            new_b = min(b, gm_hi)
            if new_a > new_b or new_a > exclude_above:
                continue
            shrunk_a = (new_a - a) > _TARSKI_STACK_SHRINK_FRAC * (b - a)
            shrunk_b = (b - new_b) > _TARSKI_STACK_SHRINK_FRAC * (b - a)
            if shrunk_a:
                p_na = max(a, gm_lo - 1e-3)
                if p_na > a:
                    evals += 1
                    f_na, s_na = _eval_ctx_residual(p_na, ctx)
                    if not s_na.ok:
                        return (
                            False,
                            RefinedRoot(s_na.failure_status, p_na, f_na, s_na, sb, False, 0),
                            evals,
                        )
                    a, fa, sa = p_na, f_na, s_na
            if shrunk_b and new_b < b:
                p_nb = min(b, gm_hi + 1e-3)
                if p_nb < b and p_nb > a:
                    evals += 1
                    f_nb, s_nb = _eval_ctx_residual(p_nb, ctx)
                    if not s_nb.ok:
                        return (
                            False,
                            RefinedRoot(s_nb.failure_status, p_nb, f_nb, sa, s_nb, False, 0),
                            evals,
                        )
                    b, fb, sb = p_nb, f_nb, s_nb
            if shrunk_a or shrunk_b:
                if sp + 1 > cap:
                    return (
                        False,
                        RefinedRoot(STATUS_SOLVER_NONCONVERGENCE, a, fa, sa, sb, False, 0),
                        evals,
                    )
                stk_a[sp], stk_fa[sp], stk_sa[sp] = a, fa, sa
                stk_b[sp], stk_fb[sp], stk_sb[sp] = b, fb, sb
                sp += 1
                continue

        if not ok_d and b - a <= _JUMP_BISECT_TOL_PA:
            if fa >= 0.0 > fb and a <= exclude_above:
                r_j = _refine_eyewall_root(Bracket(True, 0, a, fa, sa, b, fb, sb, 0), ctx)
                evals += r_j.evals
                if r_j.err != 0:
                    return False, r_j, evals
                if r_j.p_rmw <= exclude_above:
                    return True, r_j, evals
            continue

        pm = (0.5 * (a + b)) if ok_d else _find_split_point(a, b, sa, sb, ctx)
        if pm <= a or pm >= b:
            pm = 0.5 * (a + b)
            if pm <= a or pm >= b:
                continue
        evals += 1
        fm, sm = _eval_ctx_residual(pm, ctx)
        if not sm.ok:
            return False, RefinedRoot(sm.failure_status, pm, fm, sm, sb, False, 0), evals

        if sp + 2 > cap:
            return (
                False,
                RefinedRoot(STATUS_SOLVER_NONCONVERGENCE, a, fa, sa, sb, False, 0),
                evals,
            )

        if want_highest:
            stk_a[sp], stk_fa[sp], stk_sa[sp] = a, fa, sa
            stk_b[sp], stk_fb[sp], stk_sb[sp] = pm, fm, sm
            sp += 1
            if pm <= exclude_above:
                stk_a[sp], stk_fa[sp], stk_sa[sp] = pm, fm, sm
                stk_b[sp], stk_fb[sp], stk_sb[sp] = b, fb, sb
                sp += 1
        else:
            if pm <= exclude_above:
                stk_a[sp], stk_fa[sp], stk_sa[sp] = pm, fm, sm
                stk_b[sp], stk_fb[sp], stk_sb[sp] = b, fb, sb
                sp += 1
            stk_a[sp], stk_fa[sp], stk_sa[sp] = a, fa, sa
            stk_b[sp], stk_fb[sp], stk_sb[sp] = pm, fm, sm
            sp += 1

    return False, dummy_root, evals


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
        return _failed_column(STATUS_MISSING_SST, 0)
    if not math.isnan(opts.sst_min) and _MIN_VALID_SST_K < sst <= opts.sst_min:
        return _failed_column(STATUS_COLD_SST, 0)
    if math.isnan(p_msl):
        return _failed_column(STATUS_MISSING_PRESSURE, 0)

    env, prep_code = prepare_sounding(
        p,
        T,
        R,
        opts.p_top,
        opts.skip_subsurface_nans,
        opts.zero_missing_upper_humidity,
        thermo,
        shared_log_p,
        use_shared_p,
    )
    if prep_code != 0:
        return _failed_column(prep_code, 0)

    if not math.isfinite(sst) or sst <= _MIN_VALID_SST_K or sst >= _MAX_VALID_SST_K:
        return _failed_column(STATUS_UNPHYSICAL_INPUT, 0)
    if not math.isfinite(p_msl) or p_msl <= 0.0:
        return _failed_column(STATUS_UNPHYSICAL_INPUT, 0)

    es_sst = saturation_vapor_pressure(sst, thermo)
    es_t0 = saturation_vapor_pressure(env.T[0], thermo)
    ev_surface = vapor_pressure(env.R[0], p_msl, thermo)
    p_cap = env.p[0] if math.isinf(opts.p_launch_cap) else opts.p_launch_cap
    p_init_launch = min(p_msl, p_cap)
    if max(es_sst, es_t0, ev_surface) >= min(p_msl, p_init_launch):
        return _failed_column(STATUS_UNPHYSICAL_INPUT, 0)

    ascent_ambient = lift_parcel_prepared(
        env.T[0], env.R[0], env.p[0], env, opts.pseudo_adiabatic, thermo
    )
    if ascent_ambient.status >= PARCEL_FAILURE_MIN:
        return _failed_column(_parcel_failure_to_status(ascent_ambient.status), 0)
    cape_ambient = ascent_ambient.cape

    p_floor = compute_p_floor(es_sst, ev_surface, env, opts.p_rmw_min, thermo)
    ctx = ColumnContext(
        sst=sst,
        es_sst=es_sst,
        ev_surface=ev_surface,
        env=env,
        cape_ambient=cape_ambient,
        p_msl=p_msl,
        p_floor=p_floor,
        opts=opts,
        thermo=thermo,
    )

    # 1. Evaluate at p_msl first for immediate zero-PI equilibrium check.
    evals = 1
    f_msl, state_msl = _eval_ctx_residual(p_msl, ctx)
    if not state_msl.ok:
        return _failed_column(state_msl.failure_status, evals)

    if abs(f_msl) <= _ROOT_TOL_PA:
        root_upper = RefinedRoot(0, p_msl, f_msl, state_msl, state_msl, False, 0)
    else:
        if p_floor >= p_msl:
            return _failed_column(STATUS_HYPERCANE_NO_EQUILIBRIUM, evals)

        # 2a. Fast Picard/secant top-down predictor on [p_floor, p_msl].
        brk = _bracket_eyewall_pressure(p_msl, f_msl, state_msl, ctx)
        evals += brk.evals
        if brk.err != 0 and brk.err != STATUS_HYPERCANE_NO_EQUILIBRIUM:
            return _failed_column(brk.err, evals)

        if brk.found:
            r0 = _refine_eyewall_root(brk, ctx)
            evals += r0.evals
            if r0.err != 0:
                return _failed_column(r0.err, evals)
            # 2b. Certify that no higher [+, -] equilibrium was skipped in (r0.p_rmw + 1 Pa, p_msl].
            if p_msl - r0.p_rmw > _DISTINCT_ROOT_SEP_PA:
                b_a2 = min(p_msl, p_cap)
                certified_a2 = False
                if b_a2 <= r0.p_rmw:
                    certified_a2 = True
                else:
                    _, dgh_a2, ok_a2 = exact_dg_dp_bounds_smooth(
                        r0.p_rmw, r0.state_best, b_a2, state_msl, ctx
                    )
                    if (
                        ok_a2
                        and dgh_a2 < 1.0
                        and r0.f_rmw + (dgh_a2 - 1.0) * _DISTINCT_ROOT_SEP_PA < 0.0
                    ):
                        certified_a2 = True
                if certified_a2:
                    root_upper = r0
                else:
                    has_hi, r_hi, ev_hi = interval_newton_search(
                        r0.p_rmw + 0.5 * _DISTINCT_ROOT_SEP_PA,
                        0.0,
                        r0.state_best,
                        False,
                        p_msl,
                        f_msl,
                        state_msl,
                        True,
                        p_msl,
                        ctx,
                    )
                    evals += ev_hi
                    if r_hi.err != 0:
                        return _failed_column(r_hi.err, evals)
                    if has_hi and r_hi.p_rmw - r0.p_rmw > _DISTINCT_ROOT_SEP_PA:
                        root_upper = r_hi
                    else:
                        root_upper = r0
            else:
                root_upper = r0
        else:
            # 2c. Certify hypercane non-equilibrium across all [p_floor, p_msl].
            has_any, r_any, ev_any = interval_newton_search(
                p_floor, 0.0, state_msl, False, p_msl, f_msl, state_msl, True, p_msl, ctx
            )
            evals += ev_any
            if r_any.err != 0:
                return _failed_column(r_any.err, evals)
            if not has_any:
                return _failed_column(STATUS_HYPERCANE_NO_EQUILIBRIUM, evals)
            root_upper = r_any

    # 3. Gate-free, unimodality-free certification of deeper equilibria on [p_floor, root_upper).
    multiple_equilibria = False
    root_selected = root_upper
    if root_upper.p_rmw - p_floor > _DISTINCT_ROOT_SEP_PA:
        has_deep, r_deep, ev_deep = interval_newton_search(
            p_floor,
            0.0,
            root_upper.state_best,
            False,
            root_upper.p_rmw,
            root_upper.f_rmw,
            root_upper.state_best,
            False,
            root_upper.p_rmw - _DISTINCT_ROOT_SEP_PA,
            ctx,
        )
        evals += ev_deep
        if r_deep.err != 0:
            return _failed_column(r_deep.err, evals)
        if has_deep and root_upper.p_rmw - r_deep.p_rmw > _DISTINCT_ROOT_SEP_PA:
            multiple_equilibria = True
            if opts.prefer_lower_equilibrium:
                root_selected = r_deep

    return _finalize_equilibrium(root_selected, ctx, evals, multiple_equilibria)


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
    multi_out: np.ndarray,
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
        multi_out[idx] = sol.multiple_equilibria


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
    multi_out: np.ndarray,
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
            multi_out,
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
    multi_out: np.ndarray,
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
                    multi_out,
                )
