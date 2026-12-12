"""Analytical bounds on how a parcel ascent changes with launch pressure.

The prefix d denotes a derivative with respect to the launch pressure. Suffixes a and b
denote the parcels launched at the lower and upper ends of the interval.
"""

from __future__ import annotations

import math
from typing import NamedTuple

from ._numba import njit
from ._parcel_bounds import (
    _CANDIDATE_WORK_SLACK,
    _EMPTY,
    _LAUNCH_SAT_MAX,
    _LAUNCH_SUPERSAT_MIN,
    _NO_STATE,
    _ZERO,
    Iv,
    Launch,
    Parcel,
    State,
    _add,
    _boils_at,
    _crossing_temperature_bounds,
    _div,
    _dlnes_and_lv_bounds,
    _env_at,
    _env_cell_bounds,
    _equilibrate,
    _first_level_at_or_above,
    _hull,
    _include,
    _make_launch,
    _make_parcel,
    _mul,
    _peak_upper_bound,
    _scale,
    _shift,
    _span,
    _step_pair,
    _sub,
    _trho_bounds,
)
from .constants import ThermoConstants
from .parcel import (
    Environment,
    bolton_saturation_threshold,
)
from .thermodynamics import (
    density_temperature,
    latent_heat,
    mixing_ratio,
    saturation_vapor_pressure,
)

# Entropy margin (J/(kg*K)) guarding unsaturated-vs-saturated branch boundaries against ULP flips.
_LCL_BRANCH_MARGIN: float = 1e-11


# Widest launch interval (Pa) on which a supersaturated launch gets a derivative enclosure.
_MAX_SUPERSAT_SLOPE_WIDTH_PA: float = 50.0


# Nonnegative layer indices denote possible neutral levels above every launch.
_BAND = -1  # inside the launch interval
_TOP = -2  # still buoyant at the sounding top


class Side(NamedTuple):
    """Enclosures over one continuous outflow branch."""

    dcape: Iv
    tout: Iv
    dtout: Iv


class _Peak(NamedTuple):
    """One possible local maximum of parcel work."""

    max_work: float
    layer: int
    side: Side
    buoyant_base: bool
    closed_top: bool


class ParcelSlopes(NamedTuple):
    """Zero, one or two outflow branches, ordered from lower to higher altitude."""

    branches: int
    cape: Iv
    lower: Side
    upper: Side
    p_split: float


_NO_SIDE = Side(_EMPTY, _EMPTY, _EMPTY)
_NO_SLOPES = ParcelSlopes(0, _ZERO, _NO_SIDE, _NO_SIDE, 0.0)


_NO_LEVEL_BOUNDS = (_NO_STATE, _NO_STATE, _ZERO, _ZERO, False)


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
def _launch_density_bounds(
    par: Parcel,
    la: Launch,
    lb: Launch,
    prev_a: State,
    prev_b: State,
    ds0: Iv,
    same_cell: bool,
    thermo: ThermoConstants,
) -> tuple[Iv, Iv, bool]:
    """Density temperature and slope at launch, including a possible supersaturated start."""
    a, b = la.p, lb.p
    tl = _span(prev_a[0], prev_b[0])
    rvl = _span(prev_a[1], prev_b[1])
    if par.e <= par.es * _LAUNCH_SAT_MAX:
        dtl, drvl = _ZERO, (la.dr, lb.dr)
    elif (
        par.e < par.es * _LAUNCH_SUPERSAT_MIN
        or b - a > _MAX_SUPERSAT_SLOPE_WIDTH_PA
        or not same_cell
    ):
        return _ZERO, _ZERO, False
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
                return _ZERO, _ZERO, False
            dtl = _hull(dtl, dt_dry)
            drvl = _hull(drvl, (la.dr, lb.dr))
        if (la.s <= ssat_a + margin) or (lb.s <= ssat_b + margin):
            dt_sat, drv_sat, ok_l = _saturated_slope_bounds((a, b), tl, la, lb, ds0, True, thermo)
            if not ok_l:
                return _ZERO, _ZERO, False
            dtl = _hull(dtl, dt_sat)
            drvl = _hull(drvl, drv_sat)
    trho_l, dtrho_l = _trho_slope_bounds(tl, rvl, dtl, drvl, par, la, lb, thermo)

    return trho_l, dtrho_l, True


@njit
def _outflow_temperature(
    env: Environment,
    j: int,
    is_first_layer: bool,
    la: Launch,
    lb: Launch,
    f: Iv,
    gap: Iv,
    end_drops: tuple[float, float],
    db_lo: Iv,
    db_up: Iv,
) -> tuple[Iv, Iv]:
    """The crossing moves continuously only if buoyancy drops for every launch."""
    a, b = la.p, lb.p
    gap_lo = max(gap[0], _cone_min(end_drops[0], end_drops[1], _sub(db_lo, db_up), b - a))
    if not gap_lo > 0.0:
        return _EMPTY, _EMPTY
    t_low, dt_low = (env.T[j - 1], env.T[j - 1]), _ZERO
    if is_first_layer:
        t_low, dt_low = _env_cell_bounds(env.T, env.log_p, j, (a, b), (la.log_p, lb.log_p))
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
    return to_j, dto_j


@njit
def _span_launch_cells(
    par: Parcel,
    la: Launch,
    lb: Launch,
    prev_a: State,
    prev_b: State,
    phi0: float,
    ds0: Iv,
    dtrho_l: Iv,
    jmin_a: int,
    jmin_b: int,
    env: Environment,
    thermo: ThermoConstants,
    peaks: list[_Peak],
) -> tuple[Iv, Iv, Iv, Iv, State, State, bool]:
    """Merge launches from different layers at their first common sounding level.

    Each layer carries the work from launches below it. A parcel launched inside the
    layer traverses only part of it, so include its work and slope in the hull too.
    """
    fail = (_ZERO, _ZERO, _ZERO, _ZERO, _NO_STATE, _NO_STATE, False)
    a, b = la.p, lb.p
    t_par, e_par, rd = par.t, par.e, thermo.rd
    work, dwork = _ZERO, _ZERO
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
                peaks.append(_Peak(pk, _BAND, Side(dpk, _EMPTY, _EMPTY), False, False))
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
                dpk, _, _ = _peak_slope_bounds(_ZERO, depth_c, bl, bm, dbl, dbm, p_cell, True, rd)
                peaks.append(_Peak(pk, _BAND, Side(dpk, _EMPTY, _EMPTY), False, False))
            if have_cell:
                work, dwork = _hull(work, wc), _hull(dwork, dwc)
            else:
                work, dwork, have_cell = wc, dwc, True

        b_lo, db_lo = bm, dbm

    return work, dwork, b_lo, db_lo, prev_a, prev_b, True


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
    allow_switch: bool,
) -> ParcelSlopes:
    """Bound the slopes of CAPE and, if needed, outflow temperature over launches in [a, b].

    Propagate the work interval once. A peak can win only if its upper bound reaches the
    running CAPE floor. As the floor rises, more peaks may drop out at the final comparison.
    """
    par = _make_parcel(t_par, e_par, pseudo_adiabatic, thermo)
    if _boils_at(par, a):
        return _NO_SLOPES
    nlvl = len(env.p)
    peaks: list[_Peak] = []
    cape_min = 0.0
    jmin_a = _first_level_at_or_above(env.p, a)
    jmin_b = _first_level_at_or_above(env.p, b)
    same_cell = jmin_b == jmin_a
    if jmin_a == nlvl or (not same_cell and nlvl - 1 == jmin_a):
        return _NO_SLOPES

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
        return _NO_SLOPES

    trho_l, dtrho_l, ok = _launch_density_bounds(
        par, la, lb, prev_a, prev_b, ds0, same_cell, thermo
    )
    if not ok:
        return _NO_SLOPES

    rd = thermo.rd
    work, dwork = _ZERO, _ZERO
    if same_cell:
        tv, dtv = _env_cell_bounds(env.Tv, env.log_p, jmin_a, (a, b), (la.log_p, lb.log_p))
        b_lo = _sub(trho_l, tv)
        db_lo = _sub(dtrho_l, dtv)
        lp_lower = (la.log_p, lb.log_p)
        start_j = jmin_a
    else:
        work, dwork, b_lo, db_lo, prev_a, prev_b, ok = _span_launch_cells(
            par, la, lb, prev_a, prev_b, phi0, ds0, dtrho_l, jmin_a, jmin_b, env, thermo, peaks
        )
        if not ok:
            return _NO_SLOPES
        lp_lower = (env.log_p[jmin_a], env.log_p[jmin_a])
        start_j = jmin_a + 1
        cape_min = max(cape_min, work[0])
    # Endpoint buoyancies tighten the outflow crossing only for the heated parcel.
    ba_lo = bb_lo = ba_up = bb_up = 0.0
    if need_tout:
        if same_cell:
            ba_lo = _point_trho(prev_a, par, la, thermo) - _env_at(
                env.Tv, env.log_p, jmin_a, la.log_p
            )
            bb_lo = _point_trho(prev_b, par, lb, thermo) - _env_at(
                env.Tv, env.log_p, jmin_a, lb.log_p
            )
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
            return _NO_SLOPES
        prev_a, prev_b, trho, db_up, ok_lv = _level_state_and_deriv_bounds(
            pj, lpj, par, la, prev_a, lb, prev_b, ds0, thermo
        )
        if not ok_lv:
            return _NO_SLOPES
        b_up = _shift(trho, env.Tv[j])
        if need_tout:
            ba_up = _point_trho(prev_a, par, la, thermo) - env.Tv[j]
            bb_up = _point_trho(prev_b, par, lb, thermo) - env.Tv[j]

        if b_lo[1] > 0.0 and b_up[0] <= 0.0:
            pk = _peak_upper_bound(work[1], depth[1], b_lo[1], b_up[1], rd)
            if b_lo[0] > 0.0:
                # Every launch gains at least the work up to a neutral level inside this layer.
                peak_min = 0.5 * rd * depth[0] * (b_lo[0] / (b_lo[0] - b_up[0])) * b_lo[0]
                cape_min = max(cape_min, work[0] + peak_min)
            if not (pk + _CANDIDATE_WORK_SLACK < cape_min):
                dpk, f, gap = _peak_slope_bounds(
                    dwork, depth, b_lo, b_up, db_lo, db_up, (a, b), is_first_layer, rd
                )
                tout, dtout = _EMPTY, _EMPTY
                if need_tout:
                    tout, dtout = _outflow_temperature(
                        env,
                        j,
                        is_first_layer,
                        la,
                        lb,
                        f,
                        gap,
                        (ba_lo - ba_up, bb_lo - bb_up),
                        db_lo,
                        db_up,
                    )
                peaks.append(_Peak(pk, j, Side(dpk, tout, dtout), b_lo[0] > 0.0, b_up[1] <= 0.0))

        w, dw, dp = _layer_work_bounds(
            depth, _add(b_lo, b_up), _add(db_lo, db_up), (a, b), is_first_layer, rd
        )
        work = _add(work, w)
        dwork = _add(dwork, _add(dw, dp))
        cape_min = max(cape_min, work[0])
        if j == nlvl - 1 and b_up[1] > 0.0:
            peaks.append(_Peak(work[1], _TOP, Side(dwork, _EMPTY, _EMPTY), False, False))
        b_lo, db_lo = b_up, db_up
        ba_lo, bb_lo = ba_up, bb_up

    return _winning_slopes(peaks, cape_min, env, need_tout, allow_switch)


@njit
def _winning_slopes(
    peaks: list[_Peak], cape_min: float, env: Environment, need_tout: bool, allow_switch: bool
) -> ParcelSlopes:
    """Lemma 5. Bound the maximum by the hull of the slopes of possible winners."""
    cape_hi = 0.0
    dcape, tout, dtout = _EMPTY, _EMPTY, _EMPTY
    previous = -2
    runs = 0
    top = False
    continuous_crossings = True
    for peak in peaks:
        if peak.max_work + _CANDIDATE_WORK_SLACK < cape_min:
            continue
        cape_hi = max(cape_hi, peak.max_work)
        dcape = _hull(dcape, peak.side.dcape)
        if not need_tout:
            continue
        if peak.layer == _TOP:
            top = True
        elif peak.layer == _BAND or peak.side.tout == _EMPTY:
            continuous_crossings = False
        else:
            if peak.layer != previous + 1:
                runs += 1
            previous = peak.layer
            tout = _hull(tout, peak.side.tout)
            dtout = _hull(dtout, peak.side.dtout)
    if cape_hi <= 0.0:
        if cape_min > 0.0:
            return _NO_SLOPES
        still = Side(_ZERO, (env.T[0], env.T[0]), _ZERO)
        return ParcelSlopes(1, _ZERO, still, _NO_SIDE, 0.0)
    if cape_min <= 0.0:
        dcape = _include(dcape, 0.0)
    if not math.isfinite(dcape[0]):
        return _NO_SLOPES

    cape = (cape_min, cape_hi)
    if need_tout:
        if not continuous_crossings or cape_min <= 0.0:
            return _NO_SLOPES
        if top and runs == 0:
            tout, dtout = (env.T[-1], env.T[-1]), _ZERO
        elif top or runs != 1:
            if allow_switch and not top and runs == 2:
                return _switch_slopes(peaks, cape, env)
            return _NO_SLOPES
    return ParcelSlopes(1, cape, Side(dcape, tout, dtout), _NO_SIDE, 0.0)


@njit
def _switch_slopes(peaks: list[_Peak], cape: Iv, env: Environment) -> ParcelSlopes:
    """Lemma 6. Two disjoint runs switch at most once if their work slopes are separated.

    Each run must contain exactly one neutral level for every launch. The crossing test
    already proved a positive buoyancy drop in every layer. Check the two ends of each run.
    """
    lower = _NO_SIDE
    current = _NO_SIDE
    previous = -1
    closed = False
    p_split = 0.0
    for peak in peaks:
        if peak.max_work + _CANDIDATE_WORK_SLACK < cape[0]:
            continue
        if previous < 0 or peak.layer != previous + 1:
            if not peak.buoyant_base:
                return _NO_SLOPES
            if previous >= 0:
                if not closed:
                    return _NO_SLOPES
                p_split = 0.5 * (env.p[previous] + env.p[peak.layer - 1])
                lower, current = current, _NO_SIDE
        previous = peak.layer
        closed = peak.closed_top
        current = Side(
            _hull(current.dcape, peak.side.dcape),
            _hull(current.tout, peak.side.tout),
            _hull(current.dtout, peak.side.dtout),
        )
    upper = current
    if closed and (lower.dcape[1] < upper.dcape[0] or upper.dcape[1] < lower.dcape[0]):
        return ParcelSlopes(2, cape, lower, upper, p_split)
    return _NO_SLOPES
