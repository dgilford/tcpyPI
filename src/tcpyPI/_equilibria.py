"""Which equilibria does a column have? A fast uniqueness proof and two exhaustive sweeps.

An equilibrium is a ``[+, -]`` sign change of ``F(p) = G(p) - p``. ``predict_root`` finds one;
this module settles whether it is the only one, using the bounds of ``_bounds.py``:

- :func:`is_only_equilibrium` is the common path. It shows ``F > 0`` from the floor up to a
  point ``a`` just below the candidate, ``F < 0`` from the top down to a point ``b`` above it
  (most often the top itself), and ``G' < 1`` on ``[a, b]``, where ``F`` is therefore strictly
  decreasing and has a single root.
- :func:`highest_equilibrium` and :func:`lowest_equilibrium` handle the rare column for which
  that proof does not go through, among them every column with several equilibria.

``docs/solver_mathematics.md`` states the bounds and proves the three procedures correct.
"""

from __future__ import annotations

import math

from ._bounds import (
    exact_g_interval_bounds,
    fast_g_lower_bound,
    g_lower_bound_without_ascent,
    g_slope_bounds,
    g_slope_bounds_by_outflow,
    launch_pressure_cap,
    needs_full_cape_bounds,
)
from ._column import (
    _ROOT_TOL_PA,
    ColumnContext,
    RefinedRoot,
    RmwState,
    _eval_ctx_residual,
    _refine_eyewall_root,
    _search_failure,
)
from ._numba import njit
from .status import (
    STATUS_HYPERCANE_NO_EQUILIBRIUM,
    STATUS_SOLVER_NONCONVERGENCE,
    TIER_EXCEPTIONAL,
    TIER_GLOBAL,
    TIER_ORDINARY,
    TIER_REFINED,
)

# --- Uniqueness proof ---
# Window ratios b / a tried, widest first, by the ascent-free exclusion from the floor.
_ASCENT_FREE_WINDOW_RATIOS: tuple[float, float, float, float] = (2.5, 1.5, 1.2, 1.08)
# Distance below the root (as a fraction of the pressure) at which the slope bound is first tried;
# it holds over a wider stretch without dissipative heating, where T_out does not enter.
_SLOPE_TRY_FRAC: float = 0.045
_SLOPE_TRY_FRAC_NO_DISSIPATION: float = 0.12
# After a failed slope bound, the next one waits until the wider of the two gaps beside the root
# shrank this much; the proof gives up after this many failures.
_SLOPE_RETRY_SHRINK: float = 0.4
_MAX_SLOPE_TRIES: int = 4
# An exclusion step that gains less than this fraction of the remaining gap (or 1 Pa) has stalled.
_STALL_FRAC: float = 0.05
_MAX_EXCLUSION_STEPS: int = 40
# Largest |r0 - G(p_cap)| (Pa) for which a candidate above p_cap is the constant-zone root.
_CONSTANT_ZONE_ROOT_TOL_PA: float = 1e-6

# --- Sweeps ---
# First cell as a fraction of the pressure.
_SWEEP_FIRST_CELL: float = 0.05
# A cell no wider than the root tolerance cannot be resolved further and is decided by the signs
# of F at its two ends; an outflow switch is located to the same width.
_SWEEP_MIN_CELL_PA: float = _ROOT_TOL_PA
_MAX_SWITCH_BISECTIONS: int = 64
# Narrowing a cell usually leaves an outflow switch outside it. A switch is located only in a
# cell narrower than this (Pa), which the sweep reaches when it is held up at the switch. The
# value trades evaluations against bounds and does not affect the result.
_SWEEP_SWITCH_CELL_PA: float = 1.0
# A slope-cone step is taken when it clears at least this fraction of the cell.
_SWEEP_MIN_CONE_FRAC: float = 0.25
# Factor by which a cell that gave nothing is narrowed. The slope bound is tried on cells up to
# twice as wide as the last one it settled, and on none wider than this fraction of one it did not.
_SWEEP_SHRINK: float = 0.25
_SWEEP_MAX_STEPS: int = 20000


@njit
def is_only_equilibrium(
    r0: float, f_msl: float, ctx: ColumnContext
) -> tuple[bool, float, float, int]:
    """Try to prove that ``r0`` is the only equilibrium on ``[p_floor, p_msl]``.

    Returns ``(proved, a, b, tier)``. In either case ``F > 0`` on ``[p_floor, a)`` and ``F < 0`` on
    ``(b, min(p_msl, p_cap)]``; ``proved=False`` means undecided, never that a second
    equilibrium exists.
    """
    tier = TIER_ORDINARY
    env = ctx.env
    opts = ctx.opts
    p_msl = ctx.p_msl
    p_cap = launch_pressure_cap(env, opts)
    a, b = ctx.p_floor, min(p_msl, p_cap)
    if a >= b:
        return False, a, b, tier

    # Above p_cap the launch is capped, so G is constant there and F falls with slope -1:
    # that zone holds the root G(p_cap) if it lies inside, and no root otherwise.
    g_const = f_msl + p_msl
    in_const_zone = r0 >= p_cap
    if in_const_zone:
        if abs(r0 - g_const) > _CONSTANT_ZONE_ROOT_TOL_PA:
            return False, a, b, tier
        top = p_cap
    else:
        if p_msl > p_cap and g_const >= p_cap:
            return False, a, b, tier
        top = r0

    a = _exclude_without_ascent(a, top, ctx)
    if in_const_zone and a >= top:
        return True, a, b, tier

    # Advance only from below. A negative CAPE weight requires the full enclosure
    # even here. Otherwise a single ascent per parcel suffices at each step.
    slope_try = _SLOPE_TRY_FRAC if opts.dissipative_heating else _SLOPE_TRY_FRAC_NO_DISSIPATION
    for step in range(_MAX_EXCLUSION_STEPS):
        if not in_const_zone and top - a <= slope_try * b:
            return _prove_by_slope(a, top, b, _MAX_EXCLUSION_STEPS - step, tier, ctx)

        if needs_full_cape_bounds(ctx):
            tier = TIER_REFINED
        a, cleared, stalled, ok = _advance_lower(a, top, ctx)
        if not ok:
            return False, a, b, tier
        if in_const_zone and cleared:
            return True, a, b, tier
        if stalled:
            if in_const_zone:
                return False, a, b, tier
            _, dg_hi, ok = g_slope_bounds(a, b, ctx, uniqueness=True)
            return ok and dg_hi < 1.0, a, b, TIER_REFINED
    return False, a, b, tier


@njit
def _exclude_without_ascent(a: float, top: float, ctx: ColumnContext) -> float:
    """Clear deep intervals using only the launch state and the environment."""
    t_warmest = ctx.env.T[0]
    for j in range(len(ctx.env.T)):
        t_warmest = max(t_warmest, ctx.env.T[j])

    # F > 0 on [a, e] whenever the lower bound on G exceeds e.
    while a < top:
        advanced = False
        for ratio in _ASCENT_FREE_WINDOW_RATIOS:
            e = min(top, ratio * a)
            if g_lower_bound_without_ascent(a, e, t_warmest, ctx) > e:
                a = e
                advanced = True
                break
        if not advanced:
            break
    return a


@njit
def _advance_lower(a: float, top: float, ctx: ColumnContext) -> tuple[float, bool, bool, bool]:
    """G >= g on [a, top] proves F > 0 below g. A strict excess clears top too."""
    g, ok = fast_g_lower_bound(a, top, ctx)
    if not ok:
        return a, False, False, False
    stalled = g - a <= max(1.0, _STALL_FRAC * (top - a))
    return max(a, min(g, top)), g > top, stalled, True


@njit
def _prove_by_slope(
    a: float, top: float, b: float, remaining: int, tier: int, ctx: ColumnContext
) -> tuple[bool, float, float, int]:
    """Try G' < 1 on the remaining bracket. Tighten both sides only after a failed test.

    Only interval bounds remove pressure ranges. A stall or an exhausted budget
    passes the remaining bracket to the sweeps.
    """
    tries = 0
    w_try = max(top - a, b - top)
    for _ in range(remaining):
        tried = max(top - a, b - top) <= w_try
        if tried:
            dg_lo, dg_hi, ok = g_slope_bounds(a, b, ctx, uniqueness=True)
            if ok and dg_hi < 1.0:
                return True, a, b, tier
            tries += 1
            if tries == _MAX_SLOPE_TRIES or (ok and dg_lo >= 1.0):
                return False, a, b, tier
            tier = TIER_REFINED
            w_try = _SLOPE_RETRY_SHRINK * max(top - a, b - top)
        if top - a > w_try:
            a, _, stalled, ok_g = _advance_lower(a, top, ctx)
            if not ok_g:
                return False, a, b, tier
        else:
            _, g, ok_g = exact_g_interval_bounds(top, b, ctx)
            if not ok_g:
                return False, a, b, tier
            stalled = b - g <= max(1.0, _STALL_FRAC * (b - top))
            b = min(b, max(g, top))
        if stalled:
            if tried:
                return False, a, b, tier
            _, dg_hi, ok = g_slope_bounds(a, b, ctx, uniqueness=True)
            return ok and dg_hi < 1.0, a, b, tier
    return False, a, b, tier


@njit
def _bound_failure(
    a: float, b: float, state: RmwState, ctx: ColumnContext
) -> tuple[RefinedRoot, int]:
    """Report why the bounds on ``[a, b]`` failed: the failing evaluation if there is one."""
    for p_fail in (a, b):
        _, s_fail = _eval_ctx_residual(p_fail, ctx)
        if not s_fail.ok:
            return _search_failure(s_fail.failure_status, s_fail), 2
    return _search_failure(STATUS_SOLVER_NONCONVERGENCE, state), 2


@njit
def _outflow_switch_sides(
    lo: float,
    f_lo: float,
    s_lo: RmwState,
    hi: float,
    f_hi: float,
    s_hi: RmwState,
    p_split: float,
    dg_deep: tuple[float, float],
    dg_high: tuple[float, float],
    ctx: ColumnContext,
) -> tuple[float, float, RmwState, float, float, RmwState, bool, int]:
    """Close ``[lo, hi]`` onto the outflow switch between two evaluated points.

    The outflow levels at ``lo`` and ``hi`` lie on opposite sides of ``p_split``, and the cell
    holds a single switch (``g_slope_bounds_by_outflow``), so bisecting on the side finds it.
    ``F`` jumps there and can be positive on a wedge beside it that is narrower than any cell,
    which is why the sweeps evaluate both sides. ``dg_deep`` and ``dg_high`` bound ``G'`` over
    the launches whose outflow pressure lies above and below ``p_split``.

    The bisection ends when the bracket is as narrow as the root tolerance, or earlier once
    ``|F|`` at each end exceeds what ``F`` can change by across the bracket on that side of the
    switch: ``F`` then keeps the sign of its end value on either piece. It does not end early
    while ``F(lo) > 0 > F(hi)``, where the switch itself is the equilibrium and is wanted to the
    root tolerance.

    Returns ``(p, F, state)`` below and above the switch, ``ok`` (``False`` when an evaluation
    failed, on the side that carries the failure) and the number of evaluations.
    """
    lo_side = s_lo.p_outflow > p_split
    m_deep = max(abs(dg_deep[0] - 1.0), abs(dg_deep[1] - 1.0))
    m_high = max(abs(dg_high[0] - 1.0), abs(dg_high[1] - 1.0))
    m_lo, m_hi = (m_deep, m_high) if lo_side else (m_high, m_deep)
    evals = 0
    for _ in range(_MAX_SWITCH_BISECTIONS):
        w = hi - lo
        mid = 0.5 * (lo + hi)
        if w <= _SWEEP_MIN_CELL_PA or mid <= lo or mid >= hi:
            break
        if abs(f_lo) > m_lo * w and abs(f_hi) > m_hi * w and not (f_lo > 0.0 > f_hi):
            break
        evals += 1
        f_mid, s_mid = _eval_ctx_residual(mid, ctx)
        if not s_mid.ok:
            return lo, f_lo, s_mid, hi, f_hi, s_hi, False, evals
        if (s_mid.p_outflow > p_split) == lo_side:
            lo, f_lo, s_lo = mid, f_mid, s_mid
        else:
            hi, f_hi, s_hi = mid, f_mid, s_mid
    return lo, f_lo, s_lo, hi, f_hi, s_hi, True, evals


@njit
def highest_equilibrium(
    f_msl: float,
    state_msl: RmwState,
    p_neg: float,
    hint: RefinedRoot,
    has_hint: bool,
    ctx: ColumnContext,
) -> tuple[RefinedRoot, int, int]:
    """Highest equilibrium on ``[p_floor, p_msl]`` by a downward sweep.

    ``F < 0`` is known on ``(p_neg, min(p_msl, p_cap)]`` (pass ``p_msl`` if nothing is known).
    The sweep keeps ``F < 0`` on ``(d, p_msl]`` and lowers ``d`` through cells ``[c, d]``:

    - the upper bound ``g`` on ``G`` over the cell lies below ``c``: the cell is cleared;
    - ``G' < 1`` on the cell: ``F(c) < 0`` clears it, and otherwise it holds the equilibrium
      (``hint`` itself when that lies inside);
    - ``G' >= m`` on the cell: ``F(p) <= F(d) + (1 - m)(d - p)`` clears a stretch below ``d``;
    - the cell is no wider than the root tolerance: the signs of ``F`` at its ends decide it;
    - otherwise ``F < 0`` on ``(g, d]``, and the next cell is narrower.

    ``F`` jumps where the outflow level switches between two blocks of layers. Narrowing a cell
    usually leaves such a switch outside it; a sweep that is held up at one reaches cells below
    ``_SWEEP_SWITCH_CELL_PA``. Such a cell, if it can hold one switch only, is settled exactly:
    if the outflow levels at its two ends lie in different blocks the switch is located, ``F``
    is evaluated on both sides of it, and the cell ends there, so that the slope bound of one
    block applies to it.

    Returns ``(root, evaluations, tier)``. Reaching the floor without a root gives
    ``STATUS_HYPERCANE_NO_EQUILIBRIUM``.
    """
    tier = TIER_GLOBAL
    p_msl = ctx.p_msl
    lo = ctx.p_floor
    none = _search_failure(STATUS_HYPERCANE_NO_EQUILIBRIUM, state_msl)
    if lo > p_msl:
        return none, 0, tier
    if abs(f_msl) <= _ROOT_TOL_PA:
        return RefinedRoot(0, p_msl, f_msl, state_msl, state_msl, False, 0), 0, tier
    p_cap = launch_pressure_cap(ctx.env, ctx.opts)
    d, fd, sd, have_d = p_msl, f_msl, state_msl, True
    if p_msl > p_cap:
        # G is constant on [p_cap, p_msl], so that zone holds the root G(p_cap) or none.
        g_const = f_msl + p_msl
        if g_const >= max(p_cap, lo):
            return RefinedRoot(0, g_const, 0.0, state_msl, state_msl, False, 0), 0, tier
        if lo >= p_cap:
            return none, 0, tier
        d, fd = p_cap, g_const - p_cap
    x_neg, f_neg, s_neg = d, fd, sd  # last evaluated point, where F < 0
    if p_neg < d:
        d, have_d = p_neg, False
    h = _SWEEP_FIRST_CELL * d
    w_slope = d  # widest cell on which the slope bound is still worth its cost
    # A located outflow switch below d: the points just above it (`edge`) and just below it.
    edge, f_edge, s_edge = -math.inf, fd, sd
    p_below, f_below, s_below = d, fd, sd
    w_switch = h  # width of the cell in which it was located
    fc, sc = fd, sd
    evals = 0
    for _ in range(_SWEEP_MAX_STEPS):
        if d <= lo:
            # F < 0 on (lo, p_msl]. The floor belongs to the domain: F(lo) >= 0 makes it the
            # equilibrium. Only a step that ends on the floor leaves F(lo) unevaluated.
            if not have_d:
                evals += 1
                fd, sd = _eval_ctx_residual(lo, ctx)
                if not sd.ok:
                    return _search_failure(sd.failure_status, sd), evals, tier
                if fd >= 0.0:
                    root = _refine_eyewall_root(lo, fd, sd, x_neg, f_neg, s_neg, ctx)
                    return root, evals + root.evals, tier
            return none, evals, tier
        if d <= edge:
            # F < 0 down to the switch: step across it.
            if f_edge >= 0.0:
                root = _refine_eyewall_root(edge, f_edge, s_edge, x_neg, f_neg, s_neg, ctx)
                return root, evals + root.evals, tier
            if f_below >= 0.0:  # the switch itself is the equilibrium
                root = _refine_eyewall_root(p_below, f_below, s_below, edge, f_edge, s_edge, ctx)
                return root, evals + root.evals, tier
            d, fd, sd, have_d = p_below, f_below, s_below, True
            x_neg, f_neg, s_neg = d, fd, sd
            edge = -math.inf
            h = w_slope = w_switch
            continue
        c = max(lo, d - h)
        have_c = c <= edge
        if have_c:
            c, fc, sc = edge, f_edge, s_edge
        w = d - c
        _, g_max, ok = exact_g_interval_bounds(c, d, ctx)
        if not ok:
            fail, ev = _bound_failure(c, d, sd, ctx)
            return fail, evals + ev, tier
        if g_max < c:
            d, have_d = c, False
            h *= 2.0
            continue
        tiny = w <= _SWEEP_MIN_CELL_PA
        decreasing = False
        if tiny or w <= w_slope:
            n, p_split, dg_lo, dg_hi, dg_lo_up, dg_hi_up = g_slope_bounds_by_outflow(
                c, d, ctx, allow_switch=w <= _SWEEP_SWITCH_CELL_PA
            )
            smooth = n == 1
            if n == 2:
                tier = TIER_EXCEPTIONAL
                if not have_d:
                    evals += 1
                    fd, sd = _eval_ctx_residual(d, ctx)
                    if not sd.ok:
                        return _search_failure(sd.failure_status, sd), evals, tier
                    if fd >= 0.0:
                        root = _refine_eyewall_root(d, fd, sd, x_neg, f_neg, s_neg, ctx)
                        return root, evals + root.evals, tier
                    have_d = True
                    x_neg, f_neg, s_neg = d, fd, sd
                if not have_c:
                    evals += 1
                    fc, sc = _eval_ctx_residual(c, ctx)
                    if not sc.ok:
                        return _search_failure(sc.failure_status, sc), evals, tier
                    have_c = True
                d_side = sd.p_outflow > p_split
                if (sc.p_outflow > p_split) != d_side:
                    p_below, f_below, s_below, edge, f_edge, s_edge, ok, ev = _outflow_switch_sides(
                        c, fc, sc, d, fd, sd, p_split, (dg_lo, dg_hi), (dg_lo_up, dg_hi_up), ctx
                    )
                    evals += ev
                    if not ok:
                        return _search_failure(s_below.failure_status, s_below), evals, tier
                    w_switch = w
                    c, fc, sc = edge, f_edge, s_edge
                    w = d - c
                    tiny = w <= _SWEEP_MIN_CELL_PA
                if not d_side:
                    dg_lo, dg_hi = dg_lo_up, dg_hi_up
                smooth = True
            decreasing = smooth and dg_hi < 1.0
            if not (decreasing or tiny):
                reach = 0.0
                if smooth:
                    if not have_d:
                        evals += 1
                        fd, sd = _eval_ctx_residual(d, ctx)
                        if not sd.ok:
                            return _search_failure(sd.failure_status, sd), evals, tier
                        if fd >= 0.0:
                            root = _refine_eyewall_root(d, fd, sd, x_neg, f_neg, s_neg, ctx)
                            return root, evals + root.evals, tier
                        have_d = True
                        x_neg, f_neg, s_neg = d, fd, sd
                    reach = w if dg_lo >= 1.0 else min(w, -fd / (1.0 - dg_lo))
                if reach >= _SWEEP_MIN_CONE_FRAC * w:
                    if reach >= w:
                        h *= 2.0
                    d, have_d = max(c, d - reach), False
                    w_slope = 2.0 * w
                    continue
                w_slope = _SWEEP_SHRINK * w
        if decreasing or tiny:
            if not decreasing:
                tier = TIER_EXCEPTIONAL
            if not have_c:
                evals += 1
                fc, sc = _eval_ctx_residual(c, ctx)
                if not sc.ok:
                    return _search_failure(sc.failure_status, sc), evals, tier
            if fc < 0.0:
                if not (decreasing or have_d):
                    evals += 1
                    fd, sd = _eval_ctx_residual(d, ctx)
                    if not sd.ok:
                        return _search_failure(sd.failure_status, sd), evals, tier
                    if fd >= 0.0:
                        root = _refine_eyewall_root(d, fd, sd, x_neg, f_neg, s_neg, ctx)
                        return root, evals + root.evals, tier
                d, fd, sd, have_d = c, fc, sc, True
                x_neg, f_neg, s_neg = c, fc, sc
                h *= 2.0
                w_slope = 2.0 * w
                continue
            if decreasing and has_hint and c <= hint.p_rmw <= d:
                return hint, evals, tier
            if not have_d:
                evals += 1
                fd, sd = _eval_ctx_residual(d, ctx)
                if not sd.ok:
                    return _search_failure(sd.failure_status, sd), evals, tier
                if fd >= 0.0:
                    d, fd, sd = x_neg, f_neg, s_neg
            root = _refine_eyewall_root(c, fc, sc, d, fd, sd, ctx)
            return root, evals + root.evals, tier
        # F < 0 on (g_max, d]: the next cell is as wide as that gain, which shrinks by about G'.
        h = _SWEEP_SHRINK * w
        if g_max < d:
            h = max(h, d - g_max)
            d, have_d = g_max, False
    return _search_failure(STATUS_SOLVER_NONCONVERGENCE, state_msl), evals, tier


@njit
def lowest_equilibrium(
    a: float, limit: float, hint: RefinedRoot, has_hint: bool, ctx: ColumnContext
) -> tuple[bool, RefinedRoot, int, int]:
    """Lowest equilibrium in ``(a, limit]`` by an upward sweep; ``limit`` must not exceed ``p_cap``.

    The mirror image of :func:`highest_equilibrium`, except that ``F`` may be negative at ``a``:
    the sweep then first crosses the stretch on which ``F <= 0`` and looks for the equilibrium
    only above the point where ``F`` turns positive.

    Returns ``(found, root, evaluations, tier)``. A nonzero ``root.err`` reports a failed
    evaluation or bound.
    """
    tier = TIER_GLOBAL
    none = _search_failure(0, hint.state_best)
    if a >= limit:
        return False, none, 0, tier
    evals = 1
    fa, sa = _eval_ctx_residual(a, ctx)
    if not sa.ok:
        return False, _search_failure(sa.failure_status, sa), evals, tier
    have_a = True
    if fa == 0.0:
        # F >= 0 up to a (it is the floor, or F > 0 below it): a is the equilibrium if F < 0
        # just above it, and the lower end of a stretch on which F <= 0 has none otherwise.
        evals += 1
        e0 = min(limit, a + _SWEEP_MIN_CELL_PA)
        f0, s0 = _eval_ctx_residual(e0, ctx)
        if not s0.ok:
            return False, _search_failure(s0.failure_status, s0), evals, tier
        if f0 < 0.0:
            return True, RefinedRoot(0, a, fa, sa, s0, False, 0), evals, tier
    positive = fa > 0.0  # sign of F on the stretch just below a
    x_pos, f_pos, s_pos = a, fa, sa  # last evaluated point with F > 0, once there is one
    h = _SWEEP_FIRST_CELL * a
    w_slope = limit
    # A located outflow switch above a: the points just below it (`edge`) and just above it.
    edge, f_edge, s_edge = math.inf, fa, sa
    p_above, f_above, s_above = a, fa, sa
    w_switch = h  # width of the cell in which it was located
    fe, se = fa, sa
    for _ in range(_SWEEP_MAX_STEPS):
        if a >= limit:
            return False, none, evals, tier
        if a >= edge:
            # Step across the switch: the lowest [+, -] among the stretch below and its two sides.
            if positive and f_edge <= 0.0:
                root = _refine_eyewall_root(x_pos, f_pos, s_pos, edge, f_edge, s_edge, ctx)
                return root.err == 0, root, evals + root.evals, tier
            if f_edge > 0.0 and f_above <= 0.0:  # the switch itself is the equilibrium
                root = _refine_eyewall_root(edge, f_edge, s_edge, p_above, f_above, s_above, ctx)
                return root.err == 0, root, evals + root.evals, tier
            a, fa, sa, have_a = p_above, f_above, s_above, True
            positive = fa > 0.0
            if positive:
                x_pos, f_pos, s_pos = a, fa, sa
            edge = math.inf
            h = w_slope = w_switch
            continue
        e = min(limit, a + h)
        have_e = e >= edge
        if have_e:
            e, fe, se = edge, f_edge, s_edge
        w = e - a
        g_min, g_max, ok = exact_g_interval_bounds(a, e, ctx)
        if not ok:
            fail, ev = _bound_failure(a, e, sa, ctx)
            return False, fail, evals + ev, tier
        if g_min > e if positive else g_max < a:
            a, have_a = e, False
            h *= 2.0
            continue
        tiny = w <= _SWEEP_MIN_CELL_PA
        decreasing = False
        monotone = False  # F is known not to turn back inside the cell
        if tiny or w <= w_slope:
            n, p_split, dg_lo, dg_hi, dg_lo_up, dg_hi_up = g_slope_bounds_by_outflow(
                a, e, ctx, allow_switch=w <= _SWEEP_SWITCH_CELL_PA
            )
            smooth = n == 1
            if n == 2:
                tier = TIER_EXCEPTIONAL
                if not have_a:
                    evals += 1
                    fa, sa = _eval_ctx_residual(a, ctx)
                    if not sa.ok:
                        return False, _search_failure(sa.failure_status, sa), evals, tier
                    have_a = True
                    if positive and fa <= 0.0:
                        root = _refine_eyewall_root(x_pos, f_pos, s_pos, a, fa, sa, ctx)
                        return root.err == 0, root, evals + root.evals, tier
                    if fa > 0.0:
                        positive = True
                        x_pos, f_pos, s_pos = a, fa, sa
                if not have_e:
                    evals += 1
                    fe, se = _eval_ctx_residual(e, ctx)
                    if not se.ok:
                        return False, _search_failure(se.failure_status, se), evals, tier
                    have_e = True
                a_side = sa.p_outflow > p_split
                if (se.p_outflow > p_split) != a_side:
                    edge, f_edge, s_edge, p_above, f_above, s_above, ok, ev = _outflow_switch_sides(
                        a, fa, sa, e, fe, se, p_split, (dg_lo, dg_hi), (dg_lo_up, dg_hi_up), ctx
                    )
                    evals += ev
                    if not ok:
                        return False, _search_failure(s_edge.failure_status, s_edge), evals, tier
                    w_switch = w
                    e, fe, se = edge, f_edge, s_edge
                    w = e - a
                    tiny = w <= _SWEEP_MIN_CELL_PA
                if not a_side:
                    dg_lo, dg_hi = dg_lo_up, dg_hi_up
                smooth = True
            if smooth and not positive and dg_hi <= 1.0:
                a, have_a = e, False  # F does not increase from F(a) <= 0
                h *= 2.0
                w_slope = 2.0 * w
                continue
            decreasing = smooth and dg_hi < 1.0
            monotone = smooth and ((positive and dg_hi < 1.0) or (not positive and dg_lo > 1.0))
            if not (monotone or tiny):
                reach = 0.0
                if smooth:
                    if not have_a:
                        evals += 1
                        fa, sa = _eval_ctx_residual(a, ctx)
                        if not sa.ok:
                            return False, _search_failure(sa.failure_status, sa), evals, tier
                        have_a = True
                        if positive and fa <= 0.0:
                            root = _refine_eyewall_root(x_pos, f_pos, s_pos, a, fa, sa, ctx)
                            return root.err == 0, root, evals + root.evals, tier
                        if fa > 0.0:
                            positive = True
                            x_pos, f_pos, s_pos = a, fa, sa
                    # F(p) keeps the sign of F(a) within `reach` above a.
                    if positive:
                        reach = w if dg_lo >= 1.0 else min(w, fa / (1.0 - dg_lo))
                    elif dg_hi > 1.0:
                        reach = min(w, -fa / (dg_hi - 1.0))
                if reach >= _SWEEP_MIN_CONE_FRAC * w:
                    if reach >= w:
                        h *= 2.0
                    a, have_a = min(e, a + reach), False
                    w_slope = 2.0 * w
                    continue
                w_slope = _SWEEP_SHRINK * w
        if monotone or tiny:  # the sign of F(e) settles the cell
            if not monotone:
                tier = TIER_EXCEPTIONAL
            if not have_e:
                evals += 1
                fe, se = _eval_ctx_residual(e, ctx)
                if not se.ok:
                    return False, _search_failure(se.failure_status, se), evals, tier
            if not (monotone or have_a):
                evals += 1
                fa, sa = _eval_ctx_residual(a, ctx)
                if not sa.ok:
                    return False, _search_failure(sa.failure_status, sa), evals, tier
                have_a = True
                if positive and fa <= 0.0:
                    root = _refine_eyewall_root(x_pos, f_pos, s_pos, a, fa, sa, ctx)
                    return root.err == 0, root, evals + root.evals, tier
                if fa > 0.0:
                    positive = True
                    x_pos, f_pos, s_pos = a, fa, sa
            if fe > 0.0 or not positive:
                a, fa, sa, have_a = e, fe, se, True
                if fe > 0.0:
                    positive = True
                    x_pos, f_pos, s_pos = e, fe, se
                h *= 2.0
                w_slope = 2.0 * w
                continue
            if decreasing and has_hint and a <= hint.p_rmw <= e:
                return True, hint, evals, tier
            if not have_a:
                evals += 1
                fa, sa = _eval_ctx_residual(a, ctx)
                if not sa.ok:
                    return False, _search_failure(sa.failure_status, sa), evals, tier
                if fa <= 0.0:
                    a, fa, sa = x_pos, f_pos, s_pos
            root = _refine_eyewall_root(a, fa, sa, e, fe, se, ctx)
            return root.err == 0, root, evals + root.evals, tier
        # In the positive stretch F > 0 on [a, g): the next cell is as wide as that gain.
        h = _SWEEP_SHRINK * w
        if positive and g_min > a:
            h = max(h, g_min - a)
            a, have_a = g_min, False
    return False, _search_failure(STATUS_SOLVER_NONCONVERGENCE, hint.state_best), evals, tier
