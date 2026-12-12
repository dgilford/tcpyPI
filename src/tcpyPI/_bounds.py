"""Conservative bounds on the eyewall pressure map G over a whole interval.

The uniqueness proof uses an ascent-free estimate, a one-sided pressure bound and a
slope test. Refinement and the global search can also enclose G from both ends.
Only the sweep needs separate slopes on each side of an outflow switch.

See docs/solver_mathematics.md for the assumptions and floating-point limits.
"""

from __future__ import annotations

import math
from typing import TYPE_CHECKING

from ._numba import njit
from ._parcel_bounds import (
    _ZERO,
    Iv,
    _add,
    _div,
    _include,
    _mul,
    _sub,
    _work_upper_bound,
    fast_cape_upper_and_tout_min,
    parcel_cape_and_tout_bounds,
)
from ._parcel_slopes import (
    Side,
    parcel_cape_slope_bounds,
)
from .parcel import Environment
from .thermodynamics import density_temperature, mixing_ratio

if TYPE_CHECKING:
    from ._column import ColumnContext, KernelOptions


# Relative IEEE-754 float64 ULP safety pads on [G_min, G_max] and [G'_min, G'_max] enclosures.
_G_BOUND_REL_PAD: float = 1e-12
_DG_BOUND_REL_PAD: float = 1e-11


@njit
def launch_pressure_cap(env: Environment, opts: KernelOptions) -> float:
    """Return ``p_cap``: parcels launch from ``min(p_rmw, p_cap)``."""
    return env.p[0] if math.isinf(opts.p_launch_cap) else opts.p_launch_cap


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


@njit
def g_slope_bounds(
    a: float, b: float, ctx: ColumnContext, uniqueness: bool = False
) -> tuple[float, float, bool]:
    """Enclose ``G'(p)`` (in the Lipschitz sense) on ``[a, b]`` without knowing the regime."""
    n, _, dg_lo, dg_hi, _, _ = g_slope_bounds_by_outflow(
        a, b, ctx, allow_switch=False, uniqueness=uniqueness
    )
    if n != 1:
        return 0.0, 0.0, False
    return dg_lo, dg_hi, True


@njit
def g_slope_bounds_by_outflow(
    a: float, b: float, ctx: ColumnContext, allow_switch: bool = True, uniqueness: bool = False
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
    sat = parcel_cape_slope_bounds(
        ctx.sst, ctx.es_sst, a, b, env, pseudo, opts.dissipative_heating, thermo, allow_switch
    )
    if sat.branches == 0:
        return none
    boundary = parcel_cape_slope_bounds(
        env.T[0], ctx.ev_surface, a, b, env, pseudo, False, thermo, False
    )
    if boundary.branches == 0:
        return none
    cm, dcm = boundary.cape, boundary.lower.dcape
    dg = _g_slope_from_parcels(a, b, sat.cape, sat.lower, cm, dcm, ctx, uniqueness)
    if sat.branches == 1:
        return 1, 0.0, dg[0], dg[1], 0.0, 0.0
    dg_up = _g_slope_from_parcels(a, b, sat.cape, sat.upper, cm, dcm, ctx, False)
    return 2, sat.p_split, dg[0], dg[1], dg_up[0], dg_up[1]


@njit
def _pad_slope(dg: Iv) -> Iv:
    pad = _DG_BOUND_REL_PAD * (1.0 + max(abs(dg[0]), abs(dg[1])))
    return dg[0] - pad, dg[1] + pad


@njit
def _g_slope_from_parcels(
    a: float, b: float, cs: Iv, sat: Side, cm: Iv, dcm: Iv, ctx: ColumnContext, uniqueness: bool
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
    term = (-dcat[1] + m_dtv[0], -dcat[0] + m_dtv[1])
    denom = (thermo.rd * tvs[0], thermo.rd * tvs[1])
    if uniqueness:
        # CAT >= 0 implies 0 <= G <= p_msl. If even this envelope proves F' < 0,
        # neither exponential is needed. It already includes the zero slope at a kink.
        coarse = _pad_slope(_mul(_div((0.0, ctx.p_msl), denom), term))
        if coarse[1] < 1.0:
            return coarse
    g = (_g_value(cat[1], tvs[0], ctx), _g_value(cat[0], tvs[1], ctx))
    dg = _mul(_div(g, denom), term)
    return _pad_slope(_include(dg, 0.0) if at_kink else dg)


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
