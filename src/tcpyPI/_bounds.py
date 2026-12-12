"""Rigorous bounds on parcel CAPE, outflow temperature, and the eyewall map ``G(p)``.

Every routine bounds a quantity over a whole interval ``[a, b]`` of candidate eyewall pressures,
from one or two parcel ascents (or none):

- ``g_lower_bound_without_ascent``: a crude lower bound on ``G`` that needs no ascent;
- ``fast_g_lower_bound``: a lower bound on ``G`` from one ascent per parcel;
- ``exact_g_interval_bounds``: lower and upper bounds on ``G`` from two ascents per parcel;
- ``g_slope_bounds``: bounds on the slope ``G'`` from two ascents per parcel;
- ``g_slope_bounds_by_outflow``: the same, and where the outflow level can switch between two
  blocks of layers (a jump of ``G``), a proof that it does so once at most with the slope bounds
  on either side.

``docs/solver_mathematics.md`` states and proves the lemmas cited in the docstrings below;
``_equilibria.py`` uses the bounds to decide which equilibria a column has.

Notation: an ``Iv`` is a pair ``(lo, hi)`` of bounds. A name prefixed ``d`` is a derivative with
respect to launch pressure; suffixes ``_a`` / ``_b`` refer to the parcels launched from the lower
and upper end of the launch-pressure interval.
"""

from __future__ import annotations

import math
from typing import TYPE_CHECKING, NamedTuple

import numpy as np

from ._numba import njit
from .constants import ThermoConstants
from .parcel import (
    Environment,
    bolton_saturation_threshold,
    equilibrate_parcel_launch,
    integrate_layer_buoyancy,
    lift_parcel_prepared,
    step_parcel_level,
)
from .status import PARCEL_FAILURE_MIN, PARCEL_NO_BUOYANCY
from .thermodynamics import (
    density_temperature,
    dln_es_dT,
    latent_heat,
    mixing_ratio,
    saturation_vapor_pressure,
    total_entropy,
)

if TYPE_CHECKING:
    from ._column import ColumnContext, KernelOptions

Iv = tuple[float, float]
State = tuple[float, float, float]  # parcel (T, r_v, log p) at the level it was last stepped to

# Relative IEEE-754 float64 ULP safety pads on [G_min, G_max] and [G'_min, G'_max] enclosures.
_G_BOUND_REL_PAD: float = 1e-12
_DG_BOUND_REL_PAD: float = 1e-11
# Entropy margin (J/(kg*K)) guarding unsaturated-vs-saturated branch boundaries against ULP flips.
_LCL_BRANCH_MARGIN: float = 1e-11
# Launch vapor-pressure ratios e_par / e_s(T_par): at or below _LAUNCH_SAT_MAX the launch needs no
# equilibration, at or above _LAUNCH_SUPERSAT_MIN it condenses at launch; float64 cannot decide
# the sliver in between, so derivative enclosures refuse it.
_LAUNCH_SAT_MAX: float = 1.0 + 0.5e-14
_LAUNCH_SUPERSAT_MIN: float = 1.0 + 1.5e-14
# Widest launch interval (Pa) on which a supersaturated launch gets a derivative enclosure.
_MAX_SUPERSAT_SLOPE_WIDTH_PA: float = 50.0
# Work slack (J/kg) when deciding whether an outflow candidate can still win against CAPE_min.
_CANDIDATE_WORK_SLACK: float = 1e-9
# Bisections that locate the minimum of c_eff(T) to float64 resolution (Lemma 2a).
_C_EFF_BISECTIONS: int = 48

# Kinds of outflow candidate in parcel_cape_slope_bounds.
_LAYER: float = 0.0  # a layer above every launch
_BAND: float = 1.0  # a layer inside the launch-pressure interval
_TOP: float = 2.0  # buoyant at the sounding top

# Slope enclosures (dCAPE/dp, T_out, dT_out/dp) over the launches whose outflow level stays in
# one block of layers.
Side = tuple[Iv, Iv, Iv]

_ZERO: Iv = (0.0, 0.0)
_EMPTY: Iv = (math.inf, -math.inf)  # identity element of _hull
_NO_STATE: State = (0.0, 0.0, 0.0)
# Failure sentinels of the zeroth-order and first-order parcel enclosures.
_NO_SIDE: Side = (_EMPTY, _EMPTY, _EMPTY)
_NO_CAPE_BOUNDS = (_ZERO, (math.nan, math.nan), False)
_NO_LEVEL_BOUNDS = (_NO_STATE, _NO_STATE, _ZERO, _ZERO, False)


class Parcel(NamedTuple):
    """Parcel family launched at ``(t, r_0(p))`` with fixed vapor pressure ``e`` over ``p``."""

    t: float
    e: float
    es: float  # e_s(t)
    rh: float  # min(1, e / es)
    pseudo: bool


class Launch(NamedTuple):
    """Total-water launch state of a :class:`Parcel` at one launch pressure ``p``."""

    p: float
    log_p: float
    r: float  # r_0(p)
    dr: float  # d r_0 / dp <= 0
    s: float  # total specific entropy s_0(p)
    km: float  # moist Poisson exponent


@njit
def launch_pressure_cap(env: Environment, opts: KernelOptions) -> float:
    """Return ``p_cap``: parcels launch from ``min(p_rmw, p_cap)``."""
    return env.p[0] if math.isinf(opts.p_launch_cap) else opts.p_launch_cap


# --- Interval arithmetic ---


@njit
def _span(x: float, y: float) -> Iv:
    return min(x, y), max(x, y)


@njit
def _hull(x: Iv, y: Iv) -> Iv:
    return min(x[0], y[0]), max(x[1], y[1])


@njit
def _include(x: Iv, v: float) -> Iv:
    return min(x[0], v), max(x[1], v)


@njit
def _add(x: Iv, y: Iv) -> Iv:
    return x[0] + y[0], x[1] + y[1]


@njit
def _sub(x: Iv, y: Iv) -> Iv:
    return x[0] - y[1], x[1] - y[0]


@njit
def _shift(x: Iv, v: float) -> Iv:
    return x[0] - v, x[1] - v


@njit
def _scale(c: float, x: Iv) -> Iv:
    """``c * x`` for ``c >= 0``."""
    return c * x[0], c * x[1]


@njit
def _mul(x: Iv, y: Iv) -> Iv:
    """Interval product from the four endpoint products (not outward rounded; callers pad)."""
    p1 = x[0] * y[0]
    p2 = x[0] * y[1]
    p3 = x[1] * y[0]
    p4 = x[1] * y[1]
    return min(min(p1, p2), min(p3, p4)), max(max(p1, p2), max(p3, p4))


@njit
def _div(x: Iv, d: Iv) -> Iv:
    """Interval quotient for a strictly positive divisor ``0 < d[0] <= d[1]`` (see ``_mul``)."""
    return _mul(x, (1.0 / d[1], 1.0 / d[0]))


# --- Parcel and environment building blocks ---


@njit
def _make_parcel(t_par: float, e_par: float, pseudo: bool, thermo: ThermoConstants) -> Parcel:
    es = saturation_vapor_pressure(t_par, thermo)
    return Parcel(t_par, e_par, es, min(1.0, e_par / es) if e_par > 0.0 else 1.0, pseudo)


@njit
def _boils_at(par: Parcel, p: float) -> bool:
    """Launch boiling / vapor-pole guard: no valid parcel exists at launch pressure ``p``."""
    return p <= 0.0 or p <= par.e or par.es >= p


@njit
def _make_launch(par: Parcel, p: float, log_p: float, thermo: ThermoConstants) -> Launch:
    r = mixing_ratio(par.e, p, thermo)
    dr = -thermo.eps * par.e / ((p - par.e) * (p - par.e)) if par.e > 0.0 else 0.0
    km = (thermo.rd + r * thermo.rv) / (thermo.cpd + r * thermo.cpv)
    return Launch(p, log_p, r, dr, total_entropy(par.t, r, p, thermo), km)


@njit
def _equilibrate(par: Parcel, launch: Launch, thermo: ThermoConstants) -> tuple[State, bool]:
    """Launch-level state of the parcel (condensing any supersaturation)."""
    t, rv, ok = equilibrate_parcel_launch(par.t, launch.r, launch.p, launch.s, thermo)
    return (t, rv, launch.log_p), ok


@njit
def _step(
    pj: float, log_pj: float, par: Parcel, launch: Launch, prev: State, thermo: ThermoConstants
) -> tuple[State, bool]:
    """Step the parcel launched at ``launch`` from its state ``prev`` to pressure ``pj``."""
    t, rv, ok = step_parcel_level(
        pj,
        log_pj,
        par.t,
        launch.r,
        launch.p,
        launch.log_p,
        launch.s,
        thermo.rd / thermo.cpd,
        launch.km,
        prev[0],
        prev[1],
        prev[2],
        thermo,
    )
    return (t, rv, log_pj), ok


@njit
def _step_pair(
    pj: float,
    log_pj: float,
    par: Parcel,
    la: Launch,
    prev_a: State,
    lb: Launch,
    prev_b: State,
    thermo: ThermoConstants,
) -> tuple[State, State, Iv, Iv, bool]:
    """Step both endpoint parcels to ``pj``; returns their states and the ``(T, r_v)`` hulls."""
    sa, ok_a = _step(pj, log_pj, par, la, prev_a, thermo)
    sb, ok_b = _step(pj, log_pj, par, lb, prev_b, thermo)
    return sa, sb, _span(sa[0], sb[0]), _span(sa[1], sb[1]), ok_a and ok_b


@njit
def _first_level_at_or_above(p_levels: np.ndarray, p: float) -> int:
    """Index ``jmin(p)`` of the first sounding level with ``p_j <= p`` (``len`` if none)."""
    for j in range(len(p_levels)):
        if p_levels[j] <= p:
            return j
    return len(p_levels)


@njit
def _env_at(x: np.ndarray, log_p_levels: np.ndarray, j: int, log_p: float) -> float:
    """Interpolate profile ``x`` linearly in ``log p`` to a launch pressure with ``jmin == j``."""
    nlvl = len(x)
    if j >= nlvl:
        return x[nlvl - 1]
    value = x[j]
    if j > 0:
        weight = (log_p - log_p_levels[j]) / (log_p_levels[j - 1] - log_p_levels[j])
        value += weight * (x[j - 1] - x[j])
    return value


@njit
def _env_cell_bounds(
    x: np.ndarray, log_p_levels: np.ndarray, j: int, p: Iv, log_p: Iv
) -> tuple[Iv, Iv]:
    """Enclose profile ``x`` and ``dx/dp`` for pressures in ``p`` inside the layer below ``j``."""
    if j == 0:
        return (x[0], x[0]), _ZERO
    slope = (x[j - 1] - x[j]) / (log_p_levels[j - 1] - log_p_levels[j])
    x_iv = _span(
        x[j] + (log_p[0] - log_p_levels[j]) * slope, x[j] + (log_p[1] - log_p_levels[j]) * slope
    )
    return x_iv, _span(slope / p[0], slope / p[1])


@njit
def _crossing_temperature_bounds(f: Iv, t_low: Iv, t_up: float) -> Iv:
    """Enclose ``(1 - f) t_low + f t_up`` over the crossing fraction ``f`` and ``t_low``."""
    return (
        min((1.0 - f[0]) * t_low[0] + f[0] * t_up, (1.0 - f[1]) * t_low[0] + f[1] * t_up),
        max((1.0 - f[0]) * t_low[1] + f[0] * t_up, (1.0 - f[1]) * t_low[1] + f[1] * t_up),
    )


@njit
def _peak_upper_bound(work_max: float, depth: float, b_lo: float, b_up: float, rd: float) -> float:
    """Upper bound on the work peak of a possible LNB in a layer with ``b_lo > 0`` (Lemma 3)."""
    if b_up <= 0.0:
        return work_max + 0.5 * rd * depth * (b_lo / (b_lo - b_up)) * b_lo
    return work_max + 0.5 * rd * depth * b_lo


@njit
def _dlnes_and_lv_bounds(t: Iv, thermo: ThermoConstants) -> tuple[Iv, Iv]:
    """Enclose ``d ln e_s / dT`` and ``L_v`` (both monotone in ``T``) over ``t``."""
    return (
        _span(dln_es_dT(t[0], thermo), dln_es_dT(t[1], thermo)),
        _span(latent_heat(t[0], thermo), latent_heat(t[1], thermo)),
    )


@njit
def _c_eff_and_slope(t: float, thermo: ThermoConstants) -> tuple[float, float]:
    """``c_eff(T) = c_pv + R_v T (ln e_s)' - L_v / T`` and its derivative (Lemma 2a)."""
    dlnes = dln_es_dT(t, thermo)
    lv = latent_heat(t, thermo)
    d2lnes = -2.0 * dlnes / (thermo.bolton_b + (t - thermo.t_freeze))
    return (
        thermo.cpv + thermo.rv * t * dlnes - lv / t,
        thermo.rv * (dlnes + t * d2lnes) + (lv / t - thermo.cpvmcl) / t,
    )


@njit
def _dry_adiabat_is_coldest(par: Parcel, thermo: ThermoConstants) -> bool:
    """Whether no reversible ascent of ``par`` cools faster in ``ln p`` than the dry adiabat.

    Lemma 2a: ``d ln T / d ln p <= R_d / c_pd`` on both branches of the ascent wherever
    ``T (ln e_s)' >= c_pd / R_d`` and ``c_eff(T) >= c_pd R_v / R_d``. The first decreases in
    ``T`` and the second has a single minimum, so both are tested against the warmest state of
    any ascent: the launch temperature, times ``(e_par / e_s)^(R_d / c_pd)`` for a
    supersaturated launch, which warms as it equilibrates. With Emanuel's constants the test
    passes up to about 372 K.
    """
    pole = thermo.t_freeze - thermo.bolton_b
    if pole <= 0.0 or thermo.lv0 <= thermo.cpvmcl * thermo.t_freeze:
        return False  # not the constants the lemma is proved for
    t_hot = par.t
    if par.e > par.es:
        t_hot *= (par.e / par.es) ** (thermo.rd / thermo.cpd)
    if thermo.rd * t_hot * dln_es_dT(t_hot, thermo) < thermo.cpd:
        return False
    c_min, slope = _c_eff_and_slope(t_hot, thermo)
    if slope > 0.0:
        # t_hot lies above the minimum of c_eff, which is where its slope changes sign.
        lo, hi = pole + 1.0, t_hot
        if lo >= hi or _c_eff_and_slope(lo, thermo)[1] > 0.0:
            return False
        for _ in range(_C_EFF_BISECTIONS):
            mid = 0.5 * (lo + hi)
            if _c_eff_and_slope(mid, thermo)[1] > 0.0:
                hi = mid
            else:
                lo = mid
        c_min = min(_c_eff_and_slope(lo, thermo)[0], _c_eff_and_slope(hi, thermo)[0])
    return thermo.rd * c_min >= thermo.cpd * thermo.rv


@njit
def _trho_bounds(t: Iv, rv: Iv, par: Parcel, la: Launch, lb: Launch, thermo: ThermoConstants) -> Iv:
    """Unconditional ``T_rho`` enclosure from ``(T, r_v)`` enclosures (Lemma 2, fallback form)."""
    if par.pseudo:
        return (
            density_temperature(t[0], rv[0], rv[0], thermo),
            density_temperature(t[1], rv[1], rv[1], thermo),
        )
    return (
        t[0] * (1.0 + rv[0] / thermo.eps) / (1.0 + la.r),
        t[1] * (1.0 + rv[1] / thermo.eps) / (1.0 + lb.r),
    )


@njit
def _reversible_trho_bounds(
    pj: float, t: Iv, rv: Iv, par: Parcel, la: Launch, lb: Launch, thermo: ThermoConstants
) -> Iv:
    """Enclose reversible parcel ``T_rho(pj; p)`` for ``p in [la.p, lb.p]`` (Lemma 2).

    On the unsaturated branch, ``r_{v,j}(p) == r_0(p)`` so ``T_rho_j'(p) < 0`` unconditionally.
    On the saturated branch, ``(ln T_rho)' = T_j'/T_j + r_{v,j}'/(eps + r_{v,j}) - r_0'/(1 + r_0)``
    is non-positive whenever ``T_j'/T_j <= -|r_0'(pa)|/(1 + r_0(pb))``, giving the exact endpoint
    ordering ``[T_rho(pb), T_rho(pa)]``; otherwise fall back to the unconditional interval quotient
    ``[N_j(pb) / (1 + r_0(pa)), N_j(pa) / (1 + r_0(pb))]`` of :func:`_trho_bounds`.
    """
    if par.e == 0.0:
        return (
            density_temperature(t[0], 0.0, 0.0, thermo),
            density_temperature(t[1], 0.0, 0.0, thermo),
        )
    es_thi = saturation_vapor_pressure(t[1], thermo)
    if pj > es_thi:
        psi_min = (
            thermo.cl * math.log(par.t / t[1])
            + latent_heat(par.t, thermo) / par.t
            - thermo.rv * math.log(par.rh)
        )
        rhs_hi = -thermo.rd / (lb.p - par.e) + (lb.dr if psi_min >= 0.0 else la.dr) * psi_min
        if rhs_hi < 0.0:
            pd_lo = pj - es_thi
            dlnes, lv = _dlnes_and_lv_bounds(t, thermo)
            cpv_hi = max(thermo.cpvmcl * rv[0], thermo.cpvmcl * rv[1])
            dsdt_hi = (
                (thermo.cpd + max(la.r * thermo.cl, lb.r * thermo.cl)) / t[0]
                + (thermo.rd * es_thi / pd_lo) * dlnes[1]
                + (cpv_hi + lv[1] * rv[1] * (pj / pd_lo) * dlnes[1]) / t[0]
                - (lv[0] * rv[0]) / (t[1] * t[1])
            )
            if dsdt_hi > 0.0 and (rhs_hi / (dsdt_hi * t[1])) + (-la.dr / (1.0 + lb.r)) <= 0.0:
                return (
                    t[0] * (1.0 + rv[0] / thermo.eps) / (1.0 + lb.r),
                    t[1] * (1.0 + rv[1] / thermo.eps) / (1.0 + la.r),
                )
    return (
        t[0] * (1.0 + rv[0] / thermo.eps) / (1.0 + la.r),
        t[1] * (1.0 + rv[1] / thermo.eps) / (1.0 + lb.r),
    )


# --- Zeroth-order enclosures (Section 3) ---


class _Band(NamedTuple):
    """Launch-interval setup shared by the zeroth-order CAPE enclosures over ``[pa, pb]``."""

    jmin_a: int
    jmin_b: int
    la: Launch
    lb: Launch
    launch_a: State  # equilibrated launch state of the pa-parcel
    trho_launch_max: float  # upper bound on launch T_rho over the interval
    tv_pa: float  # environment at pa and pb
    t_pa: float
    tv_pb: float
    t_pb: float


@njit
def _launch_band(
    par: Parcel, pa: float, pb: float, env: Environment, thermo: ThermoConstants
) -> tuple[_Band, bool]:
    """Build the shared setup; requires ``jmin(pb) < len(env.p)`` and ``not _boils_at(par, pa)``."""
    jmin_a = _first_level_at_or_above(env.p, pa)
    jmin_b = _first_level_at_or_above(env.p, pb)
    la = _make_launch(par, pa, math.log(pa), thermo)
    lb = _make_launch(par, pb, math.log(pb), thermo)
    launch_a, ok = _equilibrate(par, la, thermo)
    tl_a, rvl_a = launch_a[0], launch_a[1]
    if par.pseudo or par.e <= par.es * _LAUNCH_SAT_MAX:
        trho_max = density_temperature(tl_a, rvl_a if par.pseudo else la.r, rvl_a, thermo)
    else:
        trho_max = tl_a * (1.0 + rvl_a / thermo.eps) / (1.0 + lb.r)
    band = _Band(
        jmin_a,
        jmin_b,
        la,
        lb,
        launch_a,
        trho_max,
        _env_at(env.Tv, env.log_p, jmin_a, la.log_p),
        _env_at(env.T, env.log_p, jmin_a, la.log_p),
        _env_at(env.Tv, env.log_p, jmin_b, lb.log_p),
        _env_at(env.T, env.log_p, jmin_b, lb.log_p),
    )
    return band, ok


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
) -> tuple[Iv, Iv, bool]:
    """Enclose ``(cape, t_outflow, ok)`` for parcels launched from ``p_parcel in [pa, pb]``.

    Lemma 3: both endpoint parcels are lifted, level-wise monotonicity (Lemma 1) brackets the
    buoyancy at every level, and every layer that can hold the winning LNB contributes to the
    outflow-temperature hull. ``ok=False`` means a parcel evaluation failed.
    """
    par = _make_parcel(t_par, e_par, pseudo_adiabatic, thermo)
    if _boils_at(par, pa):
        return _NO_CAPE_BOUNDS
    nlvl = len(env.p)
    t_sfc = env.T[0]
    t_top = env.T[nlvl - 1]
    if pa >= pb:
        asc = lift_parcel_prepared(
            t_par, mixing_ratio(e_par, pa, thermo), pa, env, pseudo_adiabatic, thermo
        )
        if asc.status >= PARCEL_FAILURE_MIN:
            return _NO_CAPE_BOUNDS
        to = t_sfc if asc.status == PARCEL_NO_BUOYANCY else asc.t_outflow
        return (asc.cape, asc.cape), (to, to), True
    if _first_level_at_or_above(env.p, pb) == nlvl:
        return _ZERO, (t_sfc, t_sfc), True

    band, ok_a = _launch_band(par, pa, pb, env, thermo)
    la, lb, jmin_a, jmin_b = band.la, band.lb, band.jmin_a, band.jmin_b
    prev_b, ok_b = _equilibrate(par, lb, thermo)
    if not (ok_a and ok_b):
        return _NO_CAPE_BOUNDS

    # Launch band [pa, pb]: lift the pb-parcel through it and hull the environment across it.
    tv_band = _span(band.tv_pa, band.tv_pb)
    t_band = _span(band.t_pa, band.t_pb)
    for j in range(jmin_b, jmin_a):
        tv_band = _include(tv_band, env.Tv[j])
        t_band = _include(t_band, env.T[j])
        prev_b, ok_b = _step(env.p[j], env.log_p[j], par, lb, prev_b, thermo)
        if not ok_b:
            return _NO_CAPE_BOUNDS
    prev_b, ok_b = _step(pa, la.log_p, par, lb, prev_b, thermo)
    if not ok_b:
        return _NO_CAPE_BOUNDS
    prev_a = band.launch_a
    if pseudo_adiabatic:
        trho_pa_min = density_temperature(prev_b[0], prev_b[1], prev_b[1], thermo)
    else:
        trho_pa_min, _ = _reversible_trho_bounds(
            pa, _span(prev_b[0], prev_a[0]), _span(prev_b[1], prev_a[1]), par, la, lb, thermo
        )

    # The trapezoid that ends at level jmin_a starts at a node in [pa, p_node]: the launch itself,
    # or level jmin_a - 1 for a launch below that level. Launches below it accumulate work between
    # pb and p_node first, with every node buoyancy inside b_band.
    same_cell = jmin_b == jmin_a
    lp_node = lb.log_p if same_cell else env.log_p[jmin_a - 1]
    tv_node = _span(band.tv_pa, band.tv_pb if same_cell else env.Tv[jmin_a - 1])
    band_depth = lb.log_p - lp_node
    b_band = (trho_pa_min - tv_band[1], band.trho_launch_max - tv_band[0])
    band_may_hold_lnb = not same_cell and b_band[1] > 0.0 and b_band[0] <= 0.0
    work_max_band = thermo.rd * max(0.0, b_band[1]) * band_depth
    work = (thermo.rd * min(0.0, b_band[0]) * band_depth, work_max_band)
    cape_min = 0.0
    cape_max = work_max_band
    tout = _EMPTY

    if jmin_a == nlvl:
        if need_tout_bounds:
            tout = (t_sfc, t_sfc)
            if band_may_hold_lnb:
                tout = _hull(tout, t_band)
            if b_band[1] > 0.0:
                tout = _include(tout, t_top)
        return (cape_min, cape_max), tout, True

    b_lo = (trho_pa_min - tv_node[1], band.trho_launch_max - tv_node[0])
    lp_lower = la.log_p
    # Outflow candidates as (peak upper bound, T_min, T_max): four exact slots plus a hull of the
    # remainder, so the final filter against cape_min needs no heap allocation.
    unused = (-1.0, 0.0, 0.0)
    cand0, cand1, cand2, cand3 = unused, unused, unused, unused
    cand_rest = (-1.0, math.inf, -math.inf)
    n_cand = 0

    for j in range(jmin_a, nlvl):
        pj = env.p[j]
        lpj = env.log_p[j]
        prev_a, prev_b, t, rv, ok = _step_pair(pj, lpj, par, la, prev_a, lb, prev_b, thermo)
        if not ok:
            return _NO_CAPE_BOUNDS
        if pseudo_adiabatic:
            trho = _trho_bounds(t, rv, par, la, lb, thermo)
        else:
            trho = _reversible_trho_bounds(pj, t, rv, par, la, lb, thermo)
        b_up = _shift(trho, env.Tv[j])
        depth = lp_lower - lpj
        w_min_next, pk_min, _ = integrate_layer_buoyancy(
            work[0], b_lo[0], b_up[0], depth, thermo.rd
        )
        w_max_next, _, _ = integrate_layer_buoyancy(work[1], b_lo[1], b_up[1], depth, thermo.rd)
        depth_max = depth
        if j == jmin_a:
            # The trapezoid from a node below pa is deeper.
            depth_max = lp_node - lpj
            w_min_next = min(
                w_min_next, work[0] + 0.5 * thermo.rd * depth_max * (b_lo[0] + b_up[0])
            )
            w_max_next = max(
                w_max_next, work[1] + 0.5 * thermo.rd * depth_max * (b_lo[1] + b_up[1])
            )
        is_top = j == nlvl - 1

        if b_lo[0] > 0.0 and b_up[0] <= 0.0:
            cape_min = max(cape_min, pk_min)
        elif is_top and b_up[0] > 0.0:
            cape_min = max(cape_min, w_min_next)

        if b_lo[1] > 0.0 and b_up[0] <= 0.0:
            pk_cand = _peak_upper_bound(work[1], depth_max, b_lo[1], b_up[1], thermo.rd)
            cape_max = max(cape_max, pk_cand)
            if need_tout_bounds:
                if j == jmin_a and jmin_a > 0:
                    t_low = _span(band.t_pa, env.T[jmin_a - 1] if jmin_b < jmin_a else band.t_pb)
                else:
                    t_below = env.T[j - 1] if j > 0 else env.T[j]
                    t_low = (t_below, t_below)
                if b_lo[0] > 0.0 and b_up[1] <= 0.0:
                    f = (b_lo[0] / (b_lo[0] - b_up[0]), b_lo[1] / (b_lo[1] - b_up[1]))
                    tc = _crossing_temperature_bounds(f, t_low, env.T[j])
                else:
                    tc = _include(t_low, env.T[j])
                cand = (pk_cand, tc[0], tc[1])
                if n_cand == 0:
                    cand0 = cand
                elif n_cand == 1:
                    cand1 = cand
                elif n_cand == 2:
                    cand2 = cand
                elif n_cand == 3:
                    cand3 = cand
                else:
                    cand_rest = (
                        max(cand_rest[0], cand[0]),
                        min(cand_rest[1], cand[1]),
                        max(cand_rest[2], cand[2]),
                    )
                n_cand += 1
        if is_top and b_up[1] > 0.0:
            cape_max = max(cape_max, w_max_next)

        work = (w_min_next, w_max_next)
        b_lo = b_up
        lp_lower = lpj

    if need_tout_bounds:
        slack = _CANDIDATE_WORK_SLACK
        if band_may_hold_lnb and work_max_band + slack >= cape_min:
            tout = _hull(tout, t_band)
        for cand in (cand0, cand1, cand2, cand3, cand_rest):
            if cand[0] + slack >= cape_min:
                tout = _hull(tout, (cand[1], cand[2]))
        if b_lo[1] > 0.0 and work[1] + slack >= cape_min:
            tout = _include(tout, t_top)
        if cape_min <= 0.0:
            tout = _include(tout, t_sfc)
        if not math.isfinite(tout[0]):
            tout = (env.t_min, max(t_sfc, t_top))

    return (cape_min, cape_max), tout, True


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
    par = _make_parcel(t_par, e_par, pseudo_adiabatic, thermo)
    if _boils_at(par, pa):
        return 0.0, math.nan, False
    nlvl = len(env.p)
    if _first_level_at_or_above(env.p, pb) == nlvl:
        return 0.0, env.T[0], True
    band, ok_a = _launch_band(par, pa, pb, env, thermo)
    if not ok_a:
        return 0.0, math.nan, False
    la, lb, jmin_a = band.la, band.lb, band.jmin_a

    # Launch band: the launch T_rho bound against the coldest environment end of each segment.
    # The last segment, [pa, p_node], holds the lower node of the trapezoid that ends at level
    # jmin_a; that trapezoid is integrated below, so the segment itself adds no work.
    work_max = 0.0
    tout_min = env.T[0]
    lp_node, tv_node = la.log_p, band.tv_pa
    if pa < pb:
        lp_cur, tv_cur, t_cur = lb.log_p, band.tv_pb, band.t_pb
        for j in range(band.jmin_b, jmin_a + 1):
            at_pa = j == jmin_a
            lp_next = la.log_p if at_pa else env.log_p[j]
            tv_next = band.tv_pa if at_pa else env.Tv[j]
            t_next = band.t_pa if at_pa else env.T[j]
            b_seg = band.trho_launch_max - min(tv_cur, tv_next)
            if at_pa:
                lp_node, tv_node = lp_cur, min(tv_cur, tv_next)
            if b_seg > 0.0 and (lp_cur > lp_next or not at_pa):
                if not at_pa:
                    work_max += thermo.rd * b_seg * (lp_cur - lp_next)
                if need_tout_min:
                    tout_min = min(tout_min, min(t_cur, t_next))
            lp_cur, tv_cur, t_cur = lp_next, tv_next, t_next

    if jmin_a == nlvl:
        if need_tout_min and work_max > 0.0:
            tout_min = min(tout_min, env.T[nlvl - 1])
        return work_max, tout_min, True

    cape_max = work_max
    b_lo_max = band.trho_launch_max - tv_node
    lp_lower = la.log_p
    prev_a = band.launch_a
    kd = thermo.rd / thermo.cpd
    loaded = not pseudo_adiabatic and e_par > 0.0
    dry_floor = loaded and _dry_adiabat_is_coldest(par, thermo)
    for j in range(jmin_a, nlvl):
        pj = env.p[j]
        lpj = env.log_p[j]
        prev_a, ok_a = _step(pj, lpj, par, la, prev_a, thermo)
        if not ok_a:
            return 0.0, math.nan, False
        tga, rga = prev_a[0], prev_a[1]

        if not loaded:
            trho_hi = density_temperature(tga, rga, rga, thermo)
        elif dry_floor:
            # No launch is colder at this level than the dry adiabat from t_par at the upper
            # end: equilibrating a supersaturated launch only warms it, and the ascent cools
            # no faster than the dry adiabat (Lemma 2a).
            t_lo_lb = t_par * math.exp(kd * (lpj - lb.log_p))
            _, trho_hi = _reversible_trho_bounds(
                pj, (min(tga, t_lo_lb), tga), (0.0, rga), par, la, lb, thermo
            )
        else:
            _, trho_hi = _trho_bounds((tga, tga), (rga, rga), par, la, lb, thermo)

        b_up_max = trho_hi - env.Tv[j]
        w_max_next, pk_max, _ = integrate_layer_buoyancy(
            work_max, b_lo_max, b_up_max, lp_lower - lpj, thermo.rd
        )
        if j == jmin_a and lp_node > lp_lower:
            # The trapezoid from a node below pa is deeper.
            w_deep, pk_max, _ = integrate_layer_buoyancy(
                work_max, b_lo_max, b_up_max, lp_node - lpj, thermo.rd
            )
            w_max_next = max(w_max_next, w_deep)
        if b_lo_max > 0.0:
            cape_max = max(cape_max, pk_max if b_up_max <= 0.0 else w_max_next)
            if need_tout_min:
                if j == jmin_a and jmin_a > 0:
                    t_low = band.t_pa
                else:
                    t_low = env.T[j - 1] if j > 0 else env.T[j]
                tout_min = min(tout_min, min(t_low, env.T[j]))
        elif b_up_max > 0.0:
            cape_max = max(cape_max, w_max_next)
            if need_tout_min:
                tout_min = min(tout_min, env.T[j])

        work_max = w_max_next
        b_lo_max = b_up_max
        lp_lower = lpj

    return cape_max, tout_min, True


@njit
def _alpha_bounds(tout: Iv, ctx: ColumnContext) -> Iv:
    """Enclose ``alpha = (C_k / 2 C_D) rat`` given the outflow-temperature enclosure."""
    half = 0.5 * ctx.opts.ck_cd
    if not ctx.opts.dissipative_heating:
        return half, half
    return half * (ctx.sst / tout[1]), half * (ctx.sst / tout[0])


@njit
def _cat_bounds(al: Iv, cs: Iv, cm: Iv, cape_ambient: float) -> Iv:
    """Bilinear extrema of ``alpha CAPE* + (1 - alpha) CAPE_m - CAPE_a`` (sign flip at 1)."""
    cat_lo = math.inf
    cat_hi = -math.inf
    for a in al:
        cat_lo = min(cat_lo, a * cs[0] + (1.0 - a) * (cm[0] if a <= 1.0 else cm[1]))
        cat_hi = max(cat_hi, a * cs[1] + (1.0 - a) * (cm[1] if a <= 1.0 else cm[0]))
    return cat_lo - cape_ambient, cat_hi - cape_ambient


@njit
def _mean_surface_tv(p_parcel: float, ctx: ColumnContext) -> float:
    """Mean of the ambient and sea-surface saturated virtual temperatures at ``p_parcel``."""
    rs = mixing_ratio(ctx.es_sst, p_parcel, ctx.thermo)
    return 0.5 * (ctx.env.Tv[0] + density_temperature(ctx.sst, rs, rs, ctx.thermo))


@njit
def _g_value(cat: float, tv_surface: float, ctx: ColumnContext) -> float:
    exponent = -cat / (ctx.thermo.rd * tv_surface)
    return 0.0 if exponent < -700.0 else ctx.p_msl * math.exp(exponent)


@njit
def needs_full_cape_bounds(ctx: ColumnContext) -> bool:
    """A negative weight on boundary CAPE makes two upper bounds insufficient."""
    env = ctx.env
    t_coldest = min(env.t_min, env.T[0]) if ctx.opts.dissipative_heating else ctx.sst
    return 0.5 * ctx.opts.ck_cd * (ctx.sst / t_coldest) > 1.0


@njit
def fast_g_lower_bound(a: float, b: float, ctx: ColumnContext) -> tuple[float, bool]:
    """Single-ascent lower bound ``g_min <= G(p)`` on ``[a, b]`` (Section 3.3).

    Valid as a one-sided bound only while ``alpha <= 1`` everywhere, where ``CAT`` increases in
    both CAPEs; otherwise defers to :func:`exact_g_interval_bounds`.
    """
    env = ctx.env
    opts = ctx.opts
    if needs_full_cape_bounds(ctx):
        g_min, _, ok_full = exact_g_interval_bounds(a, b, ctx)
        return g_min, ok_full

    p_cap = launch_pressure_cap(env, opts)
    pa = min(a, p_cap)
    pb = min(b, p_cap)
    cs_max, to_min, ok_s = fast_cape_upper_and_tout_min(
        ctx.sst,
        ctx.es_sst,
        pa,
        pb,
        env,
        opts.pseudo_adiabatic,
        opts.dissipative_heating,
        ctx.thermo,
    )
    if not ok_s:
        return 0.0, False
    cm_max, _, ok_m = fast_cape_upper_and_tout_min(
        env.T[0], ctx.ev_surface, pa, pb, env, opts.pseudo_adiabatic, False, ctx.thermo
    )
    if not ok_m:
        return 0.0, False

    t_warmest = env.T[0]
    for j in range(len(env.T)):
        t_warmest = max(t_warmest, env.T[j])
    al_min, al_max = _alpha_bounds((to_min, t_warmest), ctx)
    al_max = min(1.0, al_max)
    cat_hi = max(
        0.0,
        al_min * cs_max + (1.0 - al_min) * cm_max - ctx.cape_ambient,
        al_max * cs_max + (1.0 - al_max) * cm_max - ctx.cape_ambient,
    )
    return _g_value(cat_hi, _mean_surface_tv(pb, ctx), ctx) * (1.0 - _G_BOUND_REL_PAD), True


@njit
def exact_g_interval_bounds(a: float, b: float, ctx: ColumnContext) -> tuple[float, float, bool]:
    """Unconditional zeroth-order enclosure ``[g_min, g_max]`` of ``G(p)`` on ``[a, b]``."""
    env = ctx.env
    opts = ctx.opts
    p_cap = launch_pressure_cap(env, opts)
    pa = min(a, p_cap)
    pb = min(b, p_cap)
    cs, to, ok_s = parcel_cape_and_tout_bounds(
        ctx.sst,
        ctx.es_sst,
        pa,
        pb,
        env,
        opts.pseudo_adiabatic,
        opts.dissipative_heating,
        ctx.thermo,
    )
    if not ok_s:
        return 0.0, ctx.p_msl, False
    cm, _, ok_m = parcel_cape_and_tout_bounds(
        env.T[0], ctx.ev_surface, pa, pb, env, opts.pseudo_adiabatic, False, ctx.thermo
    )
    if not ok_m:
        return 0.0, ctx.p_msl, False

    cat = _cat_bounds(_alpha_bounds(to, ctx), cs, cm, ctx.cape_ambient)
    g_min = _g_value(max(0.0, cat[1]), _mean_surface_tv(pb, ctx), ctx) * (1.0 - _G_BOUND_REL_PAD)
    g_max = _g_value(max(0.0, cat[0]), _mean_surface_tv(pa, ctx), ctx) * (1.0 + _G_BOUND_REL_PAD)
    return g_min, g_max, True


# --- First-order enclosures (Section 4) ---


@njit
def _moist_entropy_h(t: float, thermo: ThermoConstants) -> float:
    """``H(T) = c_l ln T + L_v(T)/T + R_v ln(e_s(T)/e_s0)`` of Lemma 1 (Bolton form)."""
    tc = t - thermo.t_freeze
    return (
        thermo.cl * math.log(t)
        + latent_heat(t, thermo) / t
        + thermo.rv * thermo.bolton_a * tc / (thermo.bolton_b + tc)
    )


@njit
def _launch_entropy_slope_bounds(
    par: Parcel, la: Launch, lb: Launch, phi0: float, thermo: ThermoConstants
) -> Iv:
    """Enclose ``ds_0/dp`` over launch pressures ``[la.p, lb.p]``."""
    if par.e == 0.0:
        return -thermo.rd / la.p, -thermo.rd / lb.p
    phi = _mul((phi0, phi0), (la.dr, lb.dr))
    return -thermo.rd / (la.p - par.e) + phi[0], -thermo.rd / (lb.p - par.e) + phi[1]


@njit
def _unsaturated_slope_bounds(
    log_pj: float,
    par: Parcel,
    t: Iv,
    la: Launch,
    lb: Launch,
    at_launch: bool,
    thermo: ThermoConstants,
) -> tuple[Iv, bool]:
    """Enclose ``dT_j/dp`` on the unsaturated branch (Lemma 1.1).

    The state sits at a fixed sounding level, or (``at_launch``) at the launch pressure itself,
    where a supersaturated launch can equilibrate unsaturated and the pressure terms cancel.
    """
    dlnes, lv = _dlnes_and_lv_bounds(t, thermo)
    hp = (
        thermo.cpv / t[1] + thermo.rv * dlnes[0] - lv[1] / (t[0] * t[0]),
        thermo.cpv / t[0] + thermo.rv * dlnes[1] - lv[0] / (t[1] * t[1]),
    )
    if hp[0] <= 0.0:
        return _ZERO, False
    # The launch entropy clamps the relative humidity at one, which shifts H(T_par).
    h_par = _moist_entropy_h(par.t, thermo)
    if par.e > par.es:
        h_par += thermo.rv * math.log(par.e / par.es)
    h_lo = _moist_entropy_h(t[0], thermo) - h_par
    h_hi = _moist_entropy_h(t[1], thermo) - h_par
    if at_launch:
        r_br = _mul((la.dr, lb.dr), (h_lo, h_hi))
        rhs = (-r_br[1], -r_br[0])
    else:
        r_br = _mul(
            (la.dr, lb.dr),
            (thermo.rv * (la.log_p - log_pj) + h_lo, thermo.rv * (lb.log_p - log_pj) + h_hi),
        )
        rhs = (
            -(thermo.rd + la.r * thermo.rv) / la.p - r_br[1],
            -(thermo.rd + lb.r * thermo.rv) / lb.p - r_br[0],
        )
    r_hp = _mul((lb.r, la.r), hp)
    den = (thermo.cpd / t[1] + r_hp[0], thermo.cpd / t[0] + r_hp[1])
    if den[0] <= 0.0:
        return _ZERO, False
    return _div(rhs, den), True


@njit
def _saturated_slope_bounds(
    p: Iv, t: Iv, la: Launch, lb: Launch, ds0: Iv, at_launch: bool, thermo: ThermoConstants
) -> tuple[Iv, Iv, bool]:
    """Enclose ``(dT/dp, dr_v/dp)`` on the saturated branch (Lemma 1.2).

    The saturated state sits at a fixed sounding level (``p[0] == p[1]``, ``at_launch=False``) or
    at the launch pressure itself, which then varies over ``p`` and contributes the explicit
    ``dS_sat/dp`` and ``dr_s/dp`` terms (supersaturated launch equilibration).
    """
    es = (saturation_vapor_pressure(t[0], thermo), saturation_vapor_pressure(t[1], thermo))
    if es[1] >= p[0]:
        return _ZERO, _ZERO, False
    pd = (p[0] - es[1], p[1] - es[0])
    dlnes, lv = _dlnes_and_lv_bounds(t, thermo)
    rs = (thermo.eps * es[0] / pd[1], thermo.eps * es[1] / pd[0])
    cl_ln = _mul((thermo.cl * math.log(t[0]), thermo.cl * math.log(t[1])), (la.dr, lb.dr))
    rhs_lo = ds0[0] - cl_ln[1]
    rhs_hi = ds0[1] - cl_ln[0]
    if at_launch:
        rhs_lo -= -thermo.rd / pd[1] - lv[0] * thermo.eps * es[0] / (t[1] * pd[1] * pd[1])
        rhs_hi -= -thermo.rd / pd[0] - lv[1] * thermo.eps * es[1] / (t[0] * pd[0] * pd[0])

    cpv = _mul((thermo.cpvmcl, thermo.cpvmcl), rs)
    div = _div(
        (
            cpv[0] + lv[0] * rs[0] * (p[0] / pd[1]) * dlnes[0],
            cpv[1] + lv[1] * rs[1] * (p[1] / pd[0]) * dlnes[1],
        ),
        t,
    )
    dsdt = (
        (thermo.cpd + lb.r * thermo.cl) / t[1]
        + (thermo.rd * es[0] / pd[1]) * dlnes[0]
        + div[0]
        - (lv[1] * rs[1]) / (t[0] * t[0]),
        (thermo.cpd + la.r * thermo.cl) / t[0]
        + (thermo.rd * es[1] / pd[0]) * dlnes[1]
        + div[1]
        - (lv[0] * rs[0]) / (t[1] * t[1]),
    )
    if dsdt[0] <= 0.0:
        return _ZERO, _ZERO, False
    dt = _div((rhs_lo, rhs_hi), dsdt)
    drv = _mul((rs[0] * (p[0] / pd[1]) * dlnes[0], rs[1] * (p[1] / pd[0]) * dlnes[1]), dt)
    if at_launch:
        drv = (drv[0] - rs[1] / pd[0], drv[1] - rs[0] / pd[1])
    return dt, drv, True


@njit
def _trho_slope_bounds(
    t: Iv, rv: Iv, dt: Iv, drv: Iv, par: Parcel, la: Launch, lb: Launch, thermo: ThermoConstants
) -> tuple[Iv, Iv]:
    """Enclose ``(T_rho, dT_rho/dp)`` from enclosures of ``(T, r_v)`` and their ``p``-slopes."""
    trho = _trho_bounds(t, rv, par, la, lb, thermo)
    eps = thermo.eps
    if par.pseudo:
        c1 = ((1.0 + rv[0] / eps) / (1.0 + rv[1]), (1.0 + rv[1] / eps) / (1.0 + rv[0]))
        c2 = (
            t[0] * (1.0 / eps - 1.0) / ((1.0 + rv[1]) * (1.0 + rv[1])),
            t[1] * (1.0 / eps - 1.0) / ((1.0 + rv[0]) * (1.0 + rv[0])),
        )
        return trho, _add(_mul(c1, dt), _mul(c2, drv))
    num = _add(
        _mul((1.0 + rv[0] / eps, 1.0 + rv[1] / eps), dt), _mul((t[0] / eps, t[1] / eps), drv)
    )
    q1 = _div(num, (1.0 + lb.r, 1.0 + la.r))
    q2 = _mul((trho[0] / (1.0 + la.r), trho[1] / (1.0 + lb.r)), (la.dr, lb.dr))
    return trho, _sub(q1, q2)


@njit
def _level_state_and_deriv_bounds(
    pj: float,
    log_pj: float,
    par: Parcel,
    la: Launch,
    prev_a: State,
    lb: Launch,
    prev_b: State,
    ds0: Iv,
    thermo: ThermoConstants,
) -> tuple[State, State, Iv, Iv, bool]:
    """Step both endpoint parcels to ``pj`` and enclose ``(T_rho, dT_rho/dp)`` across LCL kinks.

    Returns the stepped states of the two launches, the ``T_rho`` and ``dT_rho/dp`` enclosures,
    and ``ok``. The slope enclosure is the hull over every branch (unsaturated, saturated) the
    level may be on, decided with the same ``bolton_saturation_threshold`` test as
    ``step_parcel_level``.
    """
    sa, sb, t, rv, ok = _step_pair(pj, log_pj, par, la, prev_a, lb, prev_b, thermo)
    if not ok:
        return _NO_LEVEL_BOUNDS

    if par.e == 0.0:
        kd = thermo.rd / thermo.cpd
        dt = (-kd * t[1] / la.p, -kd * t[0] / lb.p)
        drv = _ZERO
    else:
        _, _, _, ssat_a = bolton_saturation_threshold(pj, la.r, thermo)
        _, _, _, ssat_b = bolton_saturation_threshold(pj, lb.r, thermo)
        margin = _LCL_BRANCH_MARGIN
        may_be_dry = (la.s >= ssat_a - margin) or (lb.s >= ssat_b - margin)
        may_be_sat = (la.s <= ssat_a + margin) or (lb.s <= ssat_b + margin)
        if par.es * _LAUNCH_SAT_MAX < par.e < par.es * _LAUNCH_SUPERSAT_MIN:
            return _NO_LEVEL_BOUNDS

        dt = _EMPTY
        drv = _EMPTY
        if may_be_dry:
            dt_dry, ok_dry = _unsaturated_slope_bounds(log_pj, par, t, la, lb, False, thermo)
            if not ok_dry:
                return _NO_LEVEL_BOUNDS
            dt = _hull(dt, dt_dry)
            drv = _hull(drv, (la.dr, lb.dr))
        if may_be_sat:
            dt_sat, drv_sat, ok_sat = _saturated_slope_bounds(
                (pj, pj), t, la, lb, ds0, False, thermo
            )
            if not ok_sat:
                return _NO_LEVEL_BOUNDS
            dt = _hull(dt, dt_sat)
            drv = _hull(drv, drv_sat)

    trho, dtrho = _trho_slope_bounds(t, rv, dt, drv, par, la, lb, thermo)
    return sa, sb, trho, dtrho, True


@njit
def _layer_work_bounds(
    depth: Iv, b: Iv, db: Iv, p: Iv, base_moves: bool, rd: float
) -> tuple[Iv, Iv, Iv]:
    """Enclose layer work ``(R_d / 2) depth b`` and its ``p``-slope for buoyancy sum ``b``.

    Returns ``(w, dw, dp)``; ``dp`` is the variable-depth term ``+ (R_d / 2p) b`` that applies
    when the layer base is the launch pressure itself (``base_moves``), and zero otherwise.
    """
    half = (0.5 * rd * depth[0], 0.5 * rd * depth[1])
    dp = _mul((0.5 * rd / p[1], 0.5 * rd / p[0]), b) if base_moves else _ZERO
    return _mul(half, b), _mul(half, db), dp


@njit
def _peak_slope_bounds(
    dwork: Iv,
    depth: Iv,
    b_lo: Iv,
    b_up: Iv,
    db_lo: Iv,
    db_up: Iv,
    p: Iv,
    base_moves: bool,
    rd: float,
) -> tuple[Iv, Iv, Iv]:
    """Slope of the LNB peak work of one layer over the launches for which it holds the LNB.

    Returns ``(dpeak, f, gap)`` with the crossing fraction ``f`` and ``gap = b_lo - b_up`` enclosed
    over those launches (``b_lo > 0 >= b_up``).
    """
    bl_act = (max(b_lo[0], 0.0), b_lo[1])
    bu_act = (b_up[0], min(b_up[1], 0.0))
    f_lo = 0.0 if bl_act[0] <= 0.0 else bl_act[0] / (bl_act[0] - bu_act[0])
    f_hi = 1.0 if bu_act[1] >= 0.0 else bl_act[1] / (bl_act[1] - bu_act[1])
    f = (f_lo, f_hi)
    dfb = _add(
        _mul((f[0] * (2.0 - f[0]), f[1] * (2.0 - f[1])), db_lo),
        _mul((f[0] * f[0], f[1] * f[1]), db_up),
    )
    _, dadd, dp = _layer_work_bounds(depth, _mul(f, bl_act), dfb, p, base_moves, rd)
    return _add(_add(dwork, dadd), dp), f, (bl_act[0] - bu_act[1], bl_act[1] - bu_act[0])


@njit
def _point_trho(state: State, par: Parcel, launch: Launch, thermo: ThermoConstants) -> float:
    """Density temperature of one stepped parcel state."""
    return _trho_bounds((state[0], state[0]), (state[1], state[1]), par, launch, launch, thermo)[0]


@njit
def _cone_min(va: float, vb: float, d: Iv, w: float) -> float:
    """Minimum over an interval of width ``w`` of a function with end values ``va``, ``vb``.

    Its slope lies in ``d``, so the function stays above both rays ``va + d.lo t`` and
    ``vb - d.hi (w - t)``.
    """
    if d[0] >= 0.0 or d[1] <= 0.0:
        return min(va, vb)
    t = min(max((vb - d[1] * w - va) / (d[0] - d[1]), 0.0), w)
    return min(va, vb, max(va + d[0] * t, vb - d[1] * (w - t)))


@njit
def parcel_cape_slope_bounds(
    t_par: float,
    e_par: float,
    a: float,
    b: float,
    env: Environment,
    pseudo_adiabatic: bool,
    need_tout: bool,
    thermo: ThermoConstants,
) -> tuple[Iv, Iv, Iv, Iv, bool, bool]:
    """Enclose ``(CAPE, dCAPE/dp, T_out, dT_out/dp, ok, tout_smooth)`` over launches in ``[a, b]``.

    Lemma 5: CAPE is the maximum of the peak works of all outflow candidates and therefore
    continuous and piecewise smooth in the launch pressure whatever the winning plume; its slope
    lies in the hull of the slopes of every candidate that can win somewhere on the interval.
    ``T_out`` is continuous (``tout_smooth``) while the possible winners are the LNB candidates of
    a contiguous block of layers across each of which the buoyancy drops for every launch.
    """
    cape, hull, ok, smooth, _, _, _, _ = _parcel_slope_bounds_by_block(
        t_par, e_par, a, b, env, pseudo_adiabatic, need_tout, thermo
    )
    return cape, hull[0], hull[1], hull[2], ok, smooth


@njit
def _parcel_slope_bounds_by_block(
    t_par: float,
    e_par: float,
    a: float,
    b: float,
    env: Environment,
    pseudo_adiabatic: bool,
    need_tout: bool,
    thermo: ThermoConstants,
) -> tuple[Iv, Side, bool, bool, float, Side, Side, bool]:
    """The enclosures of :func:`parcel_cape_slope_bounds`, and those beside an outflow switch.

    Returns ``(CAPE, hull, ok, tout_smooth, p_split, lower, upper, single_switch)``. ``hull``
    holds the enclosures of ``(dCAPE/dp, T_out, dT_out/dp)`` over all possible winners.

    Lemma 6: ``single_switch`` reports that the possible winners are the LNB candidates of two
    blocks of layers, one with its outflow level above the pressure ``p_split`` and one below,
    that every launch has exactly one LNB in each block, and that the slopes of the two peak
    works differ in sign-definite fashion. The outflow level then changes block once at most on
    ``[a, b]``, and ``lower`` (outflow pressure above ``p_split``) and ``upper`` hold the
    enclosures over the launches of either block.
    """
    fail = (_ZERO, _NO_SIDE, False, False, 0.0, _NO_SIDE, _NO_SIDE, False)
    par = _make_parcel(t_par, e_par, pseudo_adiabatic, thermo)
    if _boils_at(par, a):
        return fail
    nlvl = len(env.p)
    t_sfc = env.T[0]
    slack = _CANDIDATE_WORK_SLACK
    # One row per outflow candidate: peak-work upper bound, its slope (lo, hi), kind, layer index,
    # then T_out (lo, hi), its slope (lo, hi) and whether those four are valid, and whether every
    # launch is buoyant at the base of the layer and none at its top.
    cand = np.empty((2 * nlvl + 4, 12))
    nc = 0
    cape_min = 0.0  # CAPE is at least the work accumulated up to any level above the launches

    jmin_a = _first_level_at_or_above(env.p, a)
    jmin_b = _first_level_at_or_above(env.p, b)
    same_cell = jmin_b == jmin_a
    if jmin_a == nlvl or (not same_cell and nlvl - 1 == jmin_a):
        return fail

    la = _make_launch(par, a, math.log(a), thermo)
    lb = _make_launch(par, b, math.log(b), thermo)
    phi0 = 0.0
    if e_par > 0.0:
        phi0 = (
            thermo.cl * math.log(t_par)
            + latent_heat(t_par, thermo) / t_par
            - thermo.rv * math.log(par.rh)
        )
    ds0 = _launch_entropy_slope_bounds(par, la, lb, phi0, thermo)
    prev_a, ok_a = _equilibrate(par, la, thermo)
    prev_b, ok_b = _equilibrate(par, lb, thermo)
    if not (ok_a and ok_b):
        return fail

    tl = _span(prev_a[0], prev_b[0])
    rvl = _span(prev_a[1], prev_b[1])
    if par.e <= par.es * _LAUNCH_SAT_MAX:
        dtl, drvl = _ZERO, (la.dr, lb.dr)
    elif (
        par.e < par.es * _LAUNCH_SUPERSAT_MIN
        or b - a > _MAX_SUPERSAT_SLOPE_WIDTH_PA
        or not same_cell
    ):
        return fail
    else:
        # The equilibrated launch changes branch at one pressure at most (the entropy excess over
        # the saturation threshold is monotone in r_0), so the two ends decide which apply.
        _, _, _, ssat_a = bolton_saturation_threshold(a, la.r, thermo)
        _, _, _, ssat_b = bolton_saturation_threshold(b, lb.r, thermo)
        margin = _LCL_BRANCH_MARGIN
        dtl, drvl = _EMPTY, _EMPTY
        if (la.s >= ssat_a - margin) or (lb.s >= ssat_b - margin):
            dt_dry, ok_l = _unsaturated_slope_bounds(0.0, par, tl, la, lb, True, thermo)
            if not ok_l:
                return fail
            dtl = _hull(dtl, dt_dry)
            drvl = _hull(drvl, (la.dr, lb.dr))
        if (la.s <= ssat_a + margin) or (lb.s <= ssat_b + margin):
            dt_sat, drv_sat, ok_l = _saturated_slope_bounds((a, b), tl, la, lb, ds0, True, thermo)
            if not ok_l:
                return fail
            dtl = _hull(dtl, dt_sat)
            drvl = _hull(drvl, drv_sat)
    trho_l, dtrho_l = _trho_slope_bounds(tl, rvl, dtl, drvl, par, la, lb, thermo)

    rd = thermo.rd
    work, dwork = _ZERO, _ZERO
    dcape = _EMPTY
    if same_cell:
        tv, dtv = _env_cell_bounds(env.Tv, env.log_p, jmin_a, (a, b), (la.log_p, lb.log_p))
        b_lo = _sub(trho_l, tv)
        db_lo = _sub(dtrho_l, dtv)
        lp_lower = (la.log_p, lb.log_p)
        start_j = jmin_a
    else:
        have_cell = False
        b_lo, db_lo = _ZERO, _ZERO
        for m in range(jmin_b, jmin_a + 1):
            pm = env.p[m]
            lpm = env.log_p[m]
            p_cell = (a if m == jmin_a else pm, b if m == jmin_b else env.p[m - 1])
            if m == jmin_a:
                lo_m, ds0_m, prev_m = la, ds0, prev_a
            else:
                lo_m = _make_launch(par, pm, lpm, thermo)
                ds0_m = (_launch_entropy_slope_bounds(par, lo_m, lb, phi0, thermo)[0], ds0[1])
                prev_m, ok_m = _equilibrate(par, lo_m, thermo)
                if not ok_m:
                    return fail
            state_m, prev_b, trho, dbm, ok_lv = _level_state_and_deriv_bounds(
                pm, lpm, par, lo_m, prev_m, lb, prev_b, ds0_m, thermo
            )
            if not ok_lv:
                return fail
            if m == jmin_a:
                prev_a = state_m
            bm = _shift(trho, env.Tv[m])

            if have_cell:
                depth_m = env.log_p[m - 1] - lpm
                if b_lo[1] > 0.0 and bm[0] <= 0.0:
                    pk = _peak_upper_bound(work[1], depth_m, b_lo[1], bm[1], rd)
                    dpk, _, _ = _peak_slope_bounds(
                        dwork, (depth_m, depth_m), b_lo, bm, db_lo, dbm, (a, b), False, rd
                    )
                    cand[nc, 0], cand[nc, 1], cand[nc, 2], cand[nc, 3] = pk, dpk[0], dpk[1], _BAND
                    nc += 1
                work = _add(work, _scale(0.5 * rd * depth_m, _add(b_lo, bm)))
                dwork = _add(dwork, _scale(0.5 * rd * depth_m, _add(db_lo, dbm)))

            if p_cell[1] > p_cell[0]:
                log_cell = (math.log(p_cell[0]), math.log(p_cell[1]))
                tv, dtv = _env_cell_bounds(env.Tv, env.log_p, m, p_cell, log_cell)
                rc_lo = mixing_ratio(e_par, p_cell[1], thermo)
                rc_hi = mixing_ratio(e_par, p_cell[0], thermo)
                bl = (
                    density_temperature(t_par, rc_lo, rc_lo, thermo) - tv[1],
                    density_temperature(t_par, rc_hi, rc_hi, thermo) - tv[0],
                )
                depth_c = _shift(log_cell, lpm)
                dbl = _sub(dtrho_l, dtv)
                wc, dwc, dpc = _layer_work_bounds(
                    depth_c, _add(bl, bm), _add(dbl, dbm), p_cell, True, rd
                )
                dwc = _add(dwc, dpc)
                if bl[1] > 0.0 and bm[0] <= 0.0:
                    pk = _peak_upper_bound(0.0, depth_c[1], bl[1], bm[1], rd)
                    dpk, _, _ = _peak_slope_bounds(
                        _ZERO, depth_c, bl, bm, dbl, dbm, p_cell, True, rd
                    )
                    cand[nc, 0], cand[nc, 1], cand[nc, 2], cand[nc, 3] = pk, dpk[0], dpk[1], _BAND
                    nc += 1
                if have_cell:
                    work, dwork = _hull(work, wc), _hull(dwork, dwc)
                else:
                    work, dwork, have_cell = wc, dwc, True

            b_lo, db_lo = bm, dbm

        lp_lower = (env.log_p[jmin_a], env.log_p[jmin_a])
        start_j = jmin_a + 1
        cape_min = max(cape_min, work[0])
    tout, dtout = _EMPTY, _EMPTY
    if same_cell:
        ba_lo = _point_trho(prev_a, par, la, thermo) - _env_at(env.Tv, env.log_p, jmin_a, la.log_p)
        bb_lo = _point_trho(prev_b, par, lb, thermo) - _env_at(env.Tv, env.log_p, jmin_a, lb.log_p)
    else:
        ba_lo = _point_trho(prev_a, par, la, thermo) - env.Tv[jmin_a]
        bb_lo = _point_trho(prev_b, par, lb, thermo) - env.Tv[jmin_a]
    for j in range(start_j, nlvl):
        pj = env.p[j]
        lpj = env.log_p[j]
        depth = _shift(lp_lower, lpj)
        lp_lower = (lpj, lpj)
        is_first_layer = same_cell and j == jmin_a
        if is_first_layer and (pj == a or pj == b):
            return fail
        prev_a, prev_b, trho, db_up, ok_lv = _level_state_and_deriv_bounds(
            pj, lpj, par, la, prev_a, lb, prev_b, ds0, thermo
        )
        if not ok_lv:
            return fail
        b_up = _shift(trho, env.Tv[j])
        ba_up = _point_trho(prev_a, par, la, thermo) - env.Tv[j]
        bb_up = _point_trho(prev_b, par, lb, thermo) - env.Tv[j]

        if b_lo[1] > 0.0 and b_up[0] <= 0.0:
            pk = _peak_upper_bound(work[1], depth[1], b_lo[1], b_up[1], rd)
            dpk, f, gap = _peak_slope_bounds(
                dwork, depth, b_lo, b_up, db_lo, db_up, (a, b), is_first_layer, rd
            )
            cand[nc, 0], cand[nc, 1], cand[nc, 2], cand[nc, 3] = pk, dpk[0], dpk[1], _LAYER
            cand[nc, 4] = j
            cand[nc, 9] = 0.0
            cand[nc, 10] = 1.0 if b_lo[0] > 0.0 else 0.0
            cand[nc, 11] = 1.0 if b_up[1] <= 0.0 else 0.0
            if b_lo[0] > 0.0:
                # Every launch gains at least the work up to a neutral level inside this layer.
                peak_min = 0.5 * rd * depth[0] * (b_lo[0] / (b_lo[0] - b_up[0])) * b_lo[0]
                cape_min = max(cape_min, work[0] + peak_min)
            if need_tout:
                # T_out moves continuously through this layer only while the buoyancy drop
                # across it stays positive for every launch.
                gap_lo = max(
                    gap[0], _cone_min(ba_lo - ba_up, bb_lo - bb_up, _sub(db_lo, db_up), b - a)
                )
                if gap_lo > 0.0:
                    t_low, dt_low = (env.T[j - 1], env.T[j - 1]), _ZERO
                    if is_first_layer:
                        t_low, dt_low = _env_cell_bounds(
                            env.T, env.log_p, j, (a, b), (la.log_p, lb.log_p)
                        )
                    # d f / dp of the crossing fraction f = b_lo / (b_lo - b_up).
                    num = _hull(
                        _add(_scale(1.0 - f[0], db_lo), _scale(f[0], db_up)),
                        _add(_scale(1.0 - f[1], db_lo), _scale(f[1], db_up)),
                    )
                    df = (
                        min(num[0] / gap_lo, num[0] / gap[1]),
                        max(num[1] / gap_lo, num[1] / gap[1]),
                    )
                    to_j = _crossing_temperature_bounds(f, t_low, env.T[j])
                    dto_j = _add(
                        _mul((1.0 - f[1], 1.0 - f[0]), dt_low),
                        _mul((env.T[j] - t_low[1], env.T[j] - t_low[0]), df),
                    )
                    cand[nc, 5], cand[nc, 6], cand[nc, 7], cand[nc, 8] = (
                        to_j[0],
                        to_j[1],
                        dto_j[0],
                        dto_j[1],
                    )
                    cand[nc, 9] = 1.0
            nc += 1

        w, dw, dp = _layer_work_bounds(
            depth, _add(b_lo, b_up), _add(db_lo, db_up), (a, b), is_first_layer, rd
        )
        work = _add(work, w)
        dwork = _add(dwork, _add(dw, dp))
        cape_min = max(cape_min, work[0])
        if j == nlvl - 1 and b_up[1] > 0.0:
            cand[nc, 0], cand[nc, 1], cand[nc, 2], cand[nc, 3] = work[1], dwork[0], dwork[1], _TOP
            nc += 1
        b_lo, db_lo = b_up, db_up
        ba_lo, bb_lo = ba_up, bb_up

    # Only candidates whose peak can reach the CAPE lower bound can hold the outflow level. The
    # layers among them form runs of consecutive layers; the first two runs are kept apart.
    cape_hi = 0.0
    n_runs = 0
    j_prev = -2
    j_below_split = -1
    j_above_split = -1
    tout_ok = True
    band_candidate = False
    top_candidate = False
    dcape_lo, tout_lo, dtout_lo = _EMPTY, _EMPTY, _EMPTY
    dcape_up, tout_up, dtout_up = _EMPTY, _EMPTY, _EMPTY
    # Every launch is buoyant at the base of the lower / upper run, and none is at its top.
    one_lnb_lo = False
    one_lnb_up = False
    top_closed_lo = False
    top_closed_up = False
    for k in range(nc):
        pk = cand[k, 0]
        if pk + slack < cape_min:
            continue
        cape_hi = max(cape_hi, pk)
        dcape = _hull(dcape, (cand[k, 1], cand[k, 2]))
        kind = cand[k, 3]
        if kind == _BAND:
            band_candidate = True
        elif kind == _TOP:
            top_candidate = True
        else:
            jk = int(cand[k, 4])
            if jk != j_prev + 1:
                n_runs += 1
                if n_runs == 1:
                    one_lnb_lo = cand[k, 10] == 1.0
                elif n_runs == 2:
                    j_below_split, j_above_split = j_prev, jk - 1
                    one_lnb_up = cand[k, 10] == 1.0
            j_prev = jk
            valid = cand[k, 9] == 1.0
            if need_tout:
                if not valid:
                    tout_ok = False
                else:
                    tout = _hull(tout, (cand[k, 5], cand[k, 6]))
                    dtout = _hull(dtout, (cand[k, 7], cand[k, 8]))
            if n_runs == 1:
                top_closed_lo = cand[k, 11] == 1.0
                dcape_lo = _hull(dcape_lo, (cand[k, 1], cand[k, 2]))
                if need_tout and valid:
                    tout_lo = _hull(tout_lo, (cand[k, 5], cand[k, 6]))
                    dtout_lo = _hull(dtout_lo, (cand[k, 7], cand[k, 8]))
            elif n_runs == 2:
                top_closed_up = cand[k, 11] == 1.0
                dcape_up = _hull(dcape_up, (cand[k, 1], cand[k, 2]))
                if need_tout and valid:
                    tout_up = _hull(tout_up, (cand[k, 5], cand[k, 6]))
                    dtout_up = _hull(dtout_up, (cand[k, 7], cand[k, 8]))
    if cape_hi <= 0.0:
        if cape_min > 0.0:
            return fail
        still = (_ZERO, (t_sfc, t_sfc), _ZERO)
        return _ZERO, still, True, True, 0.0, _NO_SIDE, _NO_SIDE, False
    if cape_min <= 0.0:
        dcape = _include(dcape, 0.0)
    if not math.isfinite(dcape[0]):
        return fail
    smooth = True
    single_switch = False
    p_split = 0.0
    if need_tout:
        t_top = env.T[nlvl - 1]
        only_layers = tout_ok and not band_candidate and not top_candidate and cape_min > 0.0
        if top_candidate and n_runs == 0 and not band_candidate and cape_min > 0.0:
            tout, dtout = (t_top, t_top), _ZERO
        else:
            smooth = only_layers and n_runs == 1
            if only_layers and n_runs == 2:
                # One LNB per launch in either run, and peak works whose difference is monotone.
                single_switch = (
                    one_lnb_lo
                    and top_closed_lo
                    and one_lnb_up
                    and top_closed_up
                    and (dcape_lo[1] < dcape_up[0] or dcape_up[1] < dcape_lo[0])
                )
                p_split = 0.5 * (env.p[j_below_split] + env.p[j_above_split])
    return (
        (cape_min, cape_hi),
        (dcape, tout, dtout),
        True,
        smooth,
        p_split,
        (dcape_lo, tout_lo, dtout_lo),
        (dcape_up, tout_up, dtout_up),
        single_switch,
    )


@njit
def g_slope_bounds(a: float, b: float, ctx: ColumnContext) -> tuple[float, float, bool]:
    """Enclose ``G'(p)`` (in the Lipschitz sense) on ``[a, b]`` without knowing the regime."""
    n, _, dg_lo, dg_hi, _, _ = g_slope_bounds_by_outflow(a, b, ctx)
    if n != 1:
        return 0.0, 0.0, False
    return dg_lo, dg_hi, True


@njit
def g_slope_bounds_by_outflow(
    a: float, b: float, ctx: ColumnContext
) -> tuple[int, float, float, float, float, float]:
    """Enclose ``G'(p)`` on ``[a, b]``, on either side of an outflow switch if there can be one.

    Returns ``(n, p_split, dg_lo, dg_hi, dg_lo_upper, dg_hi_upper)``:

    - ``n == 1``: ``G`` is continuous on ``[a, b]`` with slope in ``[dg_lo, dg_hi]``;
    - ``n == 2``: the outflow level changes side of the pressure ``p_split`` once at most on
      ``[a, b]`` (Lemma 6). ``G`` is continuous with slope in ``[dg_lo, dg_hi]`` over the launches
      whose outflow pressure is above ``p_split``, and with slope in ``[dg_lo_upper,
      dg_hi_upper]`` over the others; it can jump where the outflow level switches;
    - ``n == 0``: no bound.
    """
    none = (0, 0.0, 0.0, 0.0, 0.0, 0.0)
    env = ctx.env
    opts = ctx.opts
    thermo = ctx.thermo
    p_cap = launch_pressure_cap(env, opts)
    if a >= p_cap:
        return 1, 0.0, 0.0, 0.0, 0.0, 0.0
    if b > p_cap:
        return none
    pseudo = opts.pseudo_adiabatic
    cs, hull, ok_s, smooth_s, p_split, lower, upper, single_switch = _parcel_slope_bounds_by_block(
        ctx.sst, ctx.es_sst, a, b, env, pseudo, opts.dissipative_heating, thermo
    )
    if not ok_s or not (smooth_s or single_switch):
        return none
    cm, dcm, _, _, ok_m, _ = parcel_cape_slope_bounds(
        env.T[0], ctx.ev_surface, a, b, env, pseudo, False, thermo
    )
    if not ok_m:
        return none
    if smooth_s:
        dg = _g_slope_from_parcels(a, b, cs, hull, cm, dcm, ctx)
        return 1, 0.0, dg[0], dg[1], 0.0, 0.0
    dg = _g_slope_from_parcels(a, b, cs, lower, cm, dcm, ctx)
    dg_up = _g_slope_from_parcels(a, b, cs, upper, cm, dcm, ctx)
    return 2, p_split, dg[0], dg[1], dg_up[0], dg_up[1]


@njit
def _g_slope_from_parcels(
    a: float, b: float, cs: Iv, sat: Side, cm: Iv, dcm: Iv, ctx: ColumnContext
) -> Iv:
    """Slope of ``G`` on ``[a, b]`` from the enclosures of the two parcels."""
    opts = ctx.opts
    thermo = ctx.thermo
    dcs, to, dto = sat
    al = _alpha_bounds(to, ctx)
    dal = _ZERO
    if opts.dissipative_heating:
        half_sst = 0.5 * opts.ck_cd * ctx.sst
        dal = _mul((-half_sst / (to[0] * to[0]), -half_sst / (to[1] * to[1])), dto)
    cat = _cat_bounds(al, cs, cm, ctx.cape_ambient)
    if cat[1] <= 0.0:
        return _ZERO
    # Where CAT <= 0 the map is constant, so a CAT = 0 kink only adds the slope 0 to the hull.
    at_kink = cat[0] <= 0.0
    if at_kink:
        cat = (0.0, cat[1])
    dcat = _add(_add(_mul(al, dcs), _mul((1.0 - al[1], 1.0 - al[0]), dcm)), _mul(dal, _sub(cs, cm)))

    tvs = (_mean_surface_tv(b, ctx), _mean_surface_tv(a, ctx))
    om_e = (1.0 - thermo.eps) * ctx.es_sst
    dtvs = (
        -0.5 * ctx.sst * om_e / ((a - om_e) * (a - om_e)),
        -0.5 * ctx.sst * om_e / ((b - om_e) * (b - om_e)),
    )
    m_dtv = _mul(_div(cat, tvs), dtvs)
    fac = _div(
        (_g_value(cat[1], tvs[0], ctx), _g_value(cat[0], tvs[1], ctx)),
        (thermo.rd * tvs[0], thermo.rd * tvs[1]),
    )
    dg = _mul(fac, (-dcat[1] + m_dtv[0], -dcat[0] + m_dtv[1]))
    if at_kink:
        dg = _include(dg, 0.0)
    pad = _DG_BOUND_REL_PAD * (1.0 + max(abs(dg[0]), abs(dg[1])))
    return dg[0] - pad, dg[1] + pad


@njit
def _work_upper_bound(
    t_par: float, e_par: float, a: float, b: float, env: Environment, thermo: ThermoConstants
) -> float:
    """Upper bound, without any ascent, on the CAPE of every parcel launched from ``[a, b]``.

    A lifted parcel never exceeds its launch temperature or vapor mixing ratio, and both are
    largest for the launch at ``a``. Its density temperature therefore stays below the unloaded
    launch value ``theta`` at ``a``, and the work is at most that of a parcel held at ``theta``
    against the colder end of each environment layer above ``b`` (Lemma 4).
    """
    par = _make_parcel(t_par, e_par, True, thermo)
    if _boils_at(par, a):
        return math.inf
    state, ok = _equilibrate(par, _make_launch(par, a, math.log(a), thermo), thermo)
    if not ok:
        return math.inf
    theta = density_temperature(state[0], state[1], state[1], thermo)
    nlvl = len(env.p)
    lp_prev = math.log(b)
    work = 0.0
    for j in range(_first_level_at_or_above(env.p, b), nlvl):
        tv_min = env.Tv[j] if j == 0 else min(env.Tv[j - 1], env.Tv[j])
        if theta > tv_min:
            work += thermo.rd * (lp_prev - env.log_p[j]) * (theta - tv_min)
        lp_prev = env.log_p[j]
    return work


@njit
def g_lower_bound_without_ascent(a: float, b: float, t_warmest: float, ctx: ColumnContext) -> float:
    """Lower bound on ``G(p)`` over ``[a, b]`` that needs no parcel ascent; 0 when unavailable.

    ``t_warmest`` is the largest sounding temperature, an upper bound on ``T_out``.
    """
    env = ctx.env
    opts = ctx.opts
    p_cap = launch_pressure_cap(env, opts)
    pa = min(a, p_cap)
    pb = min(b, p_cap)
    cs_max = _work_upper_bound(ctx.sst, ctx.es_sst, pa, pb, env, ctx.thermo)
    cm_max = _work_upper_bound(env.T[0], ctx.ev_surface, pa, pb, env, ctx.thermo)
    if not (math.isfinite(cs_max) and math.isfinite(cm_max)):
        return 0.0
    al_lo, al_hi = _alpha_bounds((min(env.t_min, env.T[0]), t_warmest), ctx)
    if al_hi > 1.0:
        cat = max(al_hi * cs_max, cm_max)
    else:
        cat = max(al_lo * cs_max + (1.0 - al_lo) * cm_max, al_hi * cs_max + (1.0 - al_hi) * cm_max)
    cat = max(0.0, cat - ctx.cape_ambient)
    return _g_value(cat, _mean_surface_tv(pb, ctx), ctx) * (1.0 - _G_BOUND_REL_PAD)
