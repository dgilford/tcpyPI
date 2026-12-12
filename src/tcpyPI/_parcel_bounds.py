"""Bounds on parcel work and outflow temperature over a launch-pressure interval.

The inexpensive bounds use zero or one ascent per parcel. The full value enclosure lifts
both endpoints. The same launch and layer operations support the derivative calculations
in _parcel_slopes. An Iv stores the lower and upper endpoints of an interval.
"""

from __future__ import annotations

import math
from typing import NamedTuple

import numpy as np

from ._numba import njit
from .constants import ThermoConstants
from .parcel import (
    Environment,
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

Iv = tuple[float, float]
State = tuple[float, float, float]  # parcel (T, r_v, log p) at the level it was last stepped to


# Launch vapor-pressure ratios e_par / e_s(T_par): at or below _LAUNCH_SAT_MAX the launch needs no
# equilibration, at or above _LAUNCH_SUPERSAT_MIN it condenses at launch; float64 cannot decide
# the sliver in between, so derivative enclosures refuse it.
_LAUNCH_SAT_MAX: float = 1.0 + 0.5e-14
_LAUNCH_SUPERSAT_MIN: float = 1.0 + 1.5e-14


# Work slack (J/kg) when deciding whether an outflow candidate can still win against CAPE_min.
_CANDIDATE_WORK_SLACK: float = 1e-9
# Bisections that locate the minimum of c_eff(T) to float64 resolution (Lemma 2a).
_C_EFF_BISECTIONS: int = 48


_ZERO: Iv = (0.0, 0.0)
_EMPTY: Iv = (math.inf, -math.inf)  # identity element of _hull
_NO_STATE: State = (0.0, 0.0, 0.0)


_NO_CAPE_BOUNDS = (_ZERO, (math.nan, math.nan), False)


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
