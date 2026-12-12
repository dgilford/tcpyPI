"""Standardized Skew-T, buoyancy-work, and multi-branch fixed-point diagnostics for tcpyPI."""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass, replace
from functools import partial
from typing import Any, Literal, NamedTuple

import numpy as np

from ._column import (
    _JUMP_RESIDUAL_TOL_PA,
    ColumnContext,
    RmwState,
    _eval_ctx_residual,
    compute_p_floor,
    pressure_drop,
)
from ._inputs import PIInputs, as_mixing_ratio, pi_arrays
from ._potential_intensity import (
    PotentialIntensityDiagnostics,
    PotentialIntensityOptions,
    PotentialIntensityResult,
    potential_intensity,
)
from .constants import EMANUEL_THERMO, ThermoConstants
from .parcel import (
    Environment,
    equilibrate_parcel_launch,
    integrate_layer_buoyancy,
    lift_parcel_prepared,
    prepare_sounding,
    step_parcel_level,
)
from .status import PARCEL_OK, PARCEL_TOP_TRUNCATED, PotentialIntensityStatus
from .thermodynamics import (
    density_temperature,
    latent_heat,
    saturation_vapor_pressure,
    total_entropy,
    vapor_pressure,
)
from .thermodynamics import mixing_ratio as calc_mixing_ratio

# High-contrast scientific palette for buoyancy areas and candidate outflow branches:
FIG_BLUE = "#257DE0"
FIG_ORANGE = "#F47230"
FIG_INK = "#191919"
FIG_GRAY = "#666666"
FIG_GRID = "#DCDCDC"
FIG_GREEN = "#2E9E58"
FIG_RED = "#D8453C"
FIG_POS_INK = "#1B6B36"
FIG_NEG_INK = "#A82A24"
FIG_TEAL = "#0E7490"
_WHITE = "#ffffff"

_SKEW_GAMMA_K = 30.0  # Skew-T horizontal shear: T_C + 30 * ln(1000 hPa / p_hPa)
_PRESSURE_TICKS_HPA = (1000, 850, 700, 500, 300, 200, 150, 100, 50, 20, 10, 5, 2, 1, 0.5, 0.2, 0.1)
_TITLE_STYLE = {"loc": "left", "fontsize": 9.8, "fontweight": "bold"}
_LEGEND_STYLE = {"fontsize": 7.2, "frameon": True, "facecolor": _WHITE, "edgecolor": FIG_GRID}
# Status badge colour by family (OK, zero PI, qualified OK, masked SST); failures are red.
_BADGE_COLORS = {(0,): FIG_POS_INK, (1, 2): FIG_TEAL, (3, 4, 5): FIG_BLUE, (10, 11): FIG_GRAY}
# Candidate-branch (colour, alpha where unselected) by role; "shallow" / "single" use the default.
_BRANCH_STYLES = {"deep": (FIG_ORANGE, 0.45), "mid": (FIG_GRAY, 0.45)}
_BRANCH_STYLE_DEFAULT = (FIG_BLUE, 0.42)


_DEFAULT_OPTIONS = PotentialIntensityOptions()


def plot_sounding(
    *,
    sst: Any,
    msl: Any,
    p: Any,
    t: Any,
    mixing_ratio: Any = None,
    specific_humidity: Any = None,
    options: PotentialIntensityOptions = _DEFAULT_OPTIONS,
    thermo: ThermoConstants = EMANUEL_THERMO,
    title: str | None = None,
    subtitle: str | None = None,
    figsize: tuple[float, float] = (17.2, 7.6),
    p_min_scan_pa: float | None = None,
    fig: Any = None,
) -> Any:
    """Create a standardized Skew-T, buoyancy-region, work, and multi-branch PI diagnostic figure.

    Layout & Styling
    ----------------
    - **Column 1 — Skew-T / log-p Sounding**: Environmental ``T``, ``Td``, ``Tv``, sea-surface
      parcel path(s), skewed isotherms (making 1–3 K inversions and dry slots stand upright),
      and explicit horizontal markers for any missing/unphysical data levels.
    - **Column 2 — Parcel Buoyancy ``b(p)`` (K)**: Log-pressure axis where area is proportional
      to work, discrete sounding-level dots, ``#2E9E58`` green buoyant / ``#D8453C`` coral-red
      non-buoyant fills up to the highest candidate LNB, signed region work labels (``+W`` /
      ``-W`` in J/kg), and filled/hollow candidate LNB markers on ``b = 0``.
    - **Column 3 — Running Buoyancy Work ``W(p)`` (J/kg)**: Continuous ``W*(p)`` and boundary
      ``W_b(p)`` curves matching ``CAPE*`` and showing multi-hump candidate maxima.
    - **Column 4 — Candidate Branches ``W_c(p)`` & Fixed-Point Residual ``F_c(p)``**: Stacked
      shared-pressure panels plotting every candidate LNB branch (thick where selected, thin
      continuation where unselected) across ties and marking equilibria ``A`` / ``B``.
    """
    try:
        import matplotlib.pyplot as plt
    except ModuleNotFoundError as exc:  # pragma: no cover
        raise ModuleNotFoundError(
            "tcpyPI.plotting.plot_sounding requires 'matplotlib' to be installed."
        ) from exc

    fields, _ = pi_arrays(sst, msl, p, t, mixing_ratio, specific_humidity)
    ctx, profile = _prepare_plot(fields, options, thermo)
    if fig is None:
        fig = plt.figure(figsize=figsize, dpi=140, facecolor=_WHITE)
    else:
        fig.clf()

    ax_prof, ax_buoy, ax_work, ax_wc, ax_fp = _plot_axes(fig, ctx)
    _draw_header(fig, ctx, title, subtitle)
    _draw_skewt_panel(ax_prof, ctx, *profile)
    _draw_buoyancy_panel(ax_buoy, ctx)
    _draw_work_panel(ax_work, ctx)

    curves = None
    if ctx.can_lift:
        curves = scan_fixed_point_curve(
            sst=ctx.sst,
            msl=ctx.msl,
            env=ctx.env,
            options=options,
            thermo=thermo,
            p_min_scan_pa=p_min_scan_pa,
        )
    _draw_branches_panel(ax_wc, ax_fp, ctx, curves)
    return fig


@dataclass(frozen=True)
class ParcelCandidateLNB:
    """One candidate level of neutral buoyancy (down-crossing of parcel buoyancy)."""

    p_lnb_pa: float
    t_outflow_k: float
    work_j_kg: float
    is_top_truncated: bool
    is_selected: bool


@dataclass(frozen=True)
class BuoyancyRegion:
    """Contiguous buoyant (b >= 0) or non-buoyant (b <= 0) polygon up to highest candidate LNB."""

    is_positive: bool
    p_pa: np.ndarray
    buoyancy_k: np.ndarray
    work_j_kg: float
    p_mid_pa: float


@dataclass(frozen=True)
class ParcelProfileCurves:
    """Parcel ascent curves, discrete sounding-level buoyancies, regions, and candidate LNBs."""

    p_pa: np.ndarray
    t_parcel_k: np.ndarray
    tv_parcel_k: np.ndarray
    tv_env_k: np.ndarray
    buoyancy_k: np.ndarray
    work_j_kg: np.ndarray
    level_p_pa: np.ndarray
    level_buoyancy_k: np.ndarray
    candidates: tuple[ParcelCandidateLNB, ...]
    regions: tuple[BuoyancyRegion, ...]
    p_launch_pa: float
    p_lcl_pa: float
    p_lfc_pa: float
    p_outflow_pa: float
    t_outflow_k: float
    cape_j_kg: float


@dataclass(frozen=True)
class CandidateBranchCurve:
    """Continuous candidate-LNB branch ``c`` across eyewall pressure ``p_rmw``."""

    p_rmw_pa: np.ndarray
    work_j_kg: np.ndarray
    f_pa: np.ndarray
    p_outflow_pa: np.ndarray
    t_outflow_k: float
    selected_mask: np.ndarray
    role: str  # "shallow", "deep", "single", or "mid"


@dataclass(frozen=True)
class FixedPointScanCurves:
    """Eyewall fixed-point residual ``F(p_rmw) = G(p_rmw) - p_rmw`` and candidate branches."""

    p_rmw_pa: np.ndarray
    f_pa: np.ndarray
    g_pa: np.ndarray
    p_outflow_pa: np.ndarray
    t_outflow_k: np.ndarray
    cape_star_j_kg: np.ndarray
    cape_boundary_j_kg: np.ndarray
    jump_indices: np.ndarray
    branches: tuple[CandidateBranchCurve, ...] = ()


def _skew_x(temp_c: np.ndarray | float, p_hpa: np.ndarray | float) -> Any:
    return temp_c + _SKEW_GAMMA_K * np.log(1000.0 / np.asarray(p_hpa))


def _bolton_dewpoint(ev: float, thermo: ThermoConstants) -> float:
    """Invert Bolton (1980) ``e_s(T) = ev`` for ``T`` (K); ``nan`` beyond the formula's pole."""
    ln_ratio = math.log(ev / thermo.es0)
    denom = thermo.bolton_a - ln_ratio
    return thermo.t_freeze + thermo.bolton_b * ln_ratio / denom if denom > 0.0 else math.nan


def _dewpoint_from_mixing_ratio(
    p_pa: np.ndarray, r_kg: np.ndarray, thermo: ThermoConstants
) -> np.ndarray:
    """Environmental dewpoint (K) from mixing ratio; ``nan`` where the inputs are unusable."""
    td = np.full_like(p_pa, np.nan, dtype=np.float64)
    for i, (pv, rv) in enumerate(zip(p_pa.tolist(), r_kg.tolist(), strict=True)):
        if math.isfinite(pv) and math.isfinite(rv) and pv > 0.0 and rv > 0.0:
            ev = rv * pv / (thermo.eps + rv)
            if 0.0 < ev < pv:
                td[i] = _bolton_dewpoint(ev, thermo)
    return td


def _entropy_conserving_lcl_pa(
    t_parcel: float, r_parcel: float, p_parcel: float, thermo: ThermoConstants
) -> float:
    """Find lifting condensation level pressure (Pa) where ``s_parcel == s_sat(T_sat(r, p), p)``."""
    finite = math.isfinite(t_parcel) and math.isfinite(r_parcel) and math.isfinite(p_parcel)
    if not finite or r_parcel <= 0.0 or p_parcel <= 0.0:
        return math.nan
    if vapor_pressure(r_parcel, p_parcel, thermo) >= saturation_vapor_pressure(t_parcel, thermo):
        return p_parcel
    s_parcel = total_entropy(t_parcel, r_parcel, p_parcel, thermo)
    lo, hi = 1.0, p_parcel
    for _ in range(52):
        mid = 0.5 * (lo + hi)
        ev_m = vapor_pressure(r_parcel, mid, thermo)
        t_sat = _bolton_dewpoint(ev_m, thermo) if 0.0 < ev_m < mid else math.nan
        if math.isnan(t_sat):
            lo = mid
            continue
        s_sat = (
            (thermo.cpd + r_parcel * thermo.cl) * math.log(t_sat)
            - thermo.rd * math.log(mid - ev_m)
            + latent_heat(t_sat, thermo) * r_parcel / t_sat
        )
        if s_parcel < s_sat:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


class _Parcel:
    """Entropy-conserving parcel marched upward from its launch level via ``step_parcel_level``.

    ``t`` and ``r_vapor`` start at the equilibrated launch state and then hold the latest
    converged level, which warm-starts the next solve exactly as in ``lift_parcel_prepared``.
    """

    def __init__(
        self, t: float, r: float, p: float, pseudo_adiabatic: bool, thermo: ThermoConstants
    ) -> None:
        self.p_launch = p
        self.log_p = math.log(p)
        self.thermo = thermo
        entropy = total_entropy(t, r, p, thermo)
        kappa_dry = thermo.rd / thermo.cpd
        kappa_moist = (thermo.rd + r * thermo.rv) / (thermo.cpd + r * thermo.cpv)
        self._launch = (t, r, p, self.log_p, entropy, kappa_dry, kappa_moist)
        self._r_launch = r
        self._pseudo_adiabatic = pseudo_adiabatic
        self.t, self.r_vapor, _ = equilibrate_parcel_launch(t, r, p, entropy, thermo)

    def step(self, p: float, log_p: float) -> bool:
        """Advance to pressure ``p``; on non-convergence keep the previous ``T`` and ``r_v``."""
        t, r_vapor, converged = step_parcel_level(
            p, log_p, *self._launch, self.t, self.r_vapor, self.log_p, self.thermo
        )
        if converged:
            self.t, self.r_vapor = t, r_vapor
        self.log_p = log_p
        return converged

    def density_temperature(self) -> float:
        """Parcel ``T_rho`` (K) at the current level (condensate-loaded unless pseudo-adiabatic)."""
        r_total = self.r_vapor if self._pseudo_adiabatic else self._r_launch
        return density_temperature(self.t, r_total, self.r_vapor, self.thermo)


class _LevelAscent(NamedTuple):
    """Parcel buoyancy at the launch pressure and at every sounding level above it."""

    p: list[float]
    buoyancy: list[float]
    tv_env: list[float]
    candidates: list[ParcelCandidateLNB]
    regions: list[BuoyancyRegion]


def _opposite_signs(a: float, b: float) -> bool:
    return (a > 0.0 and b < 0.0) or (a < 0.0 and b > 0.0)


def _buoyancy_region(seg_p: list[float], seg_b: list[float], rd: float) -> BuoyancyRegion | None:
    """Build the signed work polygon spanned by buoyancy nodes between two ``b = 0`` crossings."""
    arr_p = np.asarray(seg_p, dtype=np.float64)
    arr_b = np.asarray(seg_b, dtype=np.float64)
    if float(np.max(np.abs(arr_b))) < 1e-9:
        return None
    log_lo, log_hi = np.log(arr_p[:-1]), np.log(arr_p[1:])
    dln = log_lo - log_hi
    b_pair = arr_b[:-1] + arr_b[1:]
    weights = np.abs(b_pair) * dln  # label anchor: |work|-weighted mean of log(p)
    total_weight = float(np.sum(weights))
    if total_weight > 0.0:
        p_mid = math.exp(float(np.sum(0.5 * (log_lo + log_hi) * weights) / total_weight))
    else:
        p_mid = math.sqrt(arr_p[0] * arr_p[-1])
    is_positive = float(np.sum(arr_b)) >= 0.0
    work = float(np.sum(0.5 * rd * dln * b_pair))
    return BuoyancyRegion(is_positive, arr_p, arr_b, work, p_mid)


def _work_regions(
    node_p: list[float], node_b: list[float], p_top: float, rd: float
) -> list[BuoyancyRegion]:
    """Split buoyancy nodes at each ``b = 0`` into signed work polygons, stopping at ``p_top``."""
    regions: list[BuoyancyRegion | None] = []
    seg_p, seg_b = [node_p[0]], [node_b[0]]
    for pm, bm in zip(node_p[1:], node_b[1:], strict=True):
        if pm < p_top - 1e-7:
            break
        seg_p.append(pm)
        seg_b.append(bm)
        if bm == 0.0:
            regions.append(_buoyancy_region(seg_p, seg_b, rd))
            seg_p, seg_b = [pm], [0.0]
    if len(seg_p) >= 2:
        regions.append(_buoyancy_region(seg_p, seg_b, rd))
    return [reg for reg in regions if reg is not None]


def _lift_through_levels(parcel: _Parcel, env: Environment) -> _LevelAscent:
    """Lift a freshly launched ``parcel`` through ``env``, keeping every level.

    Mirrors ``lift_parcel_prepared`` but returns buoyancy at the launch pressure and each level
    above it, every candidate LNB (the maximum-work one flagged as selected), and the signed
    work polygons below the highest candidate LNB.
    """
    p_env, log_p_env, t_env, tv_env = (a.tolist() for a in (env.p, env.log_p, env.T, env.Tv))
    p_parcel, rd = parcel.p_launch, parcel.thermo.rd
    nlvl = len(p_env)
    jmin = next((j for j in range(nlvl) if p_env[j] <= p_parcel), nlvl)
    if jmin == nlvl:
        return _LevelAscent([], [], [], [], [])

    # Interpolate environmental density temperature and temperature to the launch pressure.
    tv_launch = tv_env[jmin]
    t_lower = t_env[jmin]
    if jmin > 0:
        w = (parcel.log_p - log_p_env[jmin]) / (log_p_env[jmin - 1] - log_p_env[jmin])
        tv_launch += w * (tv_env[jmin - 1] - tv_env[jmin])
        t_lower += w * (t_env[jmin - 1] - t_env[jmin])

    b_lower = parcel.density_temperature() - tv_launch
    log_p_lower = parcel.log_p
    work = 0.0
    levels = _LevelAscent([p_parcel], [b_lower], [tv_launch], [], [])
    node_p, node_b = [p_parcel], [b_lower]  # levels plus exact b = 0 crossings
    for j in range(jmin, nlvl):
        pj, log_pj = p_env[j], log_p_env[j]
        if pj == p_parcel:
            t_lower = t_env[j]
            continue
        if not parcel.step(pj, log_pj):
            break
        b_upper = parcel.density_temperature() - tv_env[j]
        depth = log_p_lower - log_pj
        if _opposite_signs(b_lower, b_upper):
            frac = b_lower / (b_lower - b_upper)
            node_p.append(pj * math.exp((1.0 - frac) * depth))
            node_b.append(0.0)

        work_next, peak, frac_lnb = integrate_layer_buoyancy(work, b_lower, b_upper, depth, rd)
        if not math.isnan(frac_lnb) and peak > 0.0:
            p_lnb = pj * math.exp((1.0 - frac_lnb) * depth)
            t_out = t_lower + frac_lnb * (t_env[j] - t_lower)
            levels.candidates.append(ParcelCandidateLNB(p_lnb, t_out, peak, False, False))

        work = work_next
        levels.p.append(pj)
        levels.buoyancy.append(b_upper)
        levels.tv_env.append(tv_env[j])
        node_p.append(pj)
        node_b.append(b_upper)
        log_p_lower = log_pj
        b_lower = b_upper
        t_lower = t_env[j]

    if b_lower > 0.0 and work > 0.0:  # still buoyant at the sounding top
        levels.candidates.append(ParcelCandidateLNB(p_env[-1], t_lower, work, True, False))

    cands = levels.candidates
    if cands:
        best = max(range(len(cands)), key=lambda i: cands[i].work_j_kg)
        cands[best] = replace(cands[best], is_selected=True)
        p_highest_lnb = min(c.p_lnb_pa for c in cands)
        levels.regions.extend(_work_regions(node_p, node_b, p_highest_lnb, rd))
    return levels


def trace_parcel_profile(
    *,
    t_parcel: float,
    r_parcel: float,
    p_parcel: float,
    env: Environment,
    pseudo_adiabatic: bool = False,
    thermo: ThermoConstants = EMANUEL_THERMO,
    substeps: int = 4,
) -> ParcelProfileCurves | None:
    """Trace parcel ascent curves matching BE02's piecewise-linear-in-log(p) work integral.

    Parcel ``T`` and ``T_rho`` are evaluated along the entropy-conserving adiabat on a refined
    log-pressure grid for smooth Skew-T rendering, while ``buoyancy_k`` and ``work_j_kg`` follow
    the exact layer-by-layer log-pressure linear interpolation used by ``lift_parcel_prepared``
    (including exact ``b = 0`` crossings), ensuring ``work_j_kg`` at ``p_outflow`` equals
    ``CAPE*`` to floating-point round-off on any sounding resolution.
    """
    ascent = lift_parcel_prepared(
        t_parcel, r_parcel, p_parcel, env, pseudo_adiabatic=pseudo_adiabatic, thermo=thermo
    )
    if ascent.status >= 20 or len(env.p) < 2 or p_parcel <= env.p[-1]:
        return None
    launch = (t_parcel, r_parcel, p_parcel, pseudo_adiabatic, thermo)
    levels = _lift_through_levels(_Parcel(*launch), env)
    if len(levels.p) < 2:
        return None

    # Refine each layer in log(p): (p, linear b, linear env T_rho) nodes incl. b = 0 crossings.
    n_sub = max(1, int(substeps))
    nodes = [(float(levels.p[0]), levels.buoyancy[0], levels.tv_env[0])]
    for m in range(1, len(levels.p)):
        log_p_lo, log_p_hi = math.log(levels.p[m - 1]), math.log(levels.p[m])
        b_lo, b_hi = levels.buoyancy[m - 1], levels.buoyancy[m]
        tve_lo, tve_hi = levels.tv_env[m - 1], levels.tv_env[m]

        fracs = [s / n_sub for s in range(1, n_sub)]
        if _opposite_signs(b_lo, b_hi):
            f_zero = b_lo / (b_lo - b_hi)
            if all(abs(f_zero - fr) > 1e-12 for fr in fracs):
                fracs.append(f_zero)
                fracs.sort()
        for fr in [*fracs, 1.0]:
            if fr == 1.0:
                nodes.append((levels.p[m], b_hi, tve_hi))
                continue
            p_cur = math.exp(log_p_lo + fr * (log_p_hi - log_p_lo))
            b_cur = b_lo + fr * (b_hi - b_lo)
            b_cur = 0.0 if abs(b_cur) < 1e-15 else b_cur
            nodes.append((p_cur, b_cur, tve_lo + fr * (tve_hi - tve_lo)))

    columns = zip(*nodes, strict=True)
    p_grid, buoy_grid, tv_env_grid = (np.array(col, dtype=np.float64) for col in columns)
    t_par_grid = np.empty_like(p_grid)
    tv_par_grid = np.empty_like(p_grid)
    work_grid = np.zeros_like(p_grid)
    parcel = _Parcel(*launch)
    work = 0.0
    for k, (pk, b_k, _) in enumerate(nodes):
        log_pk = math.log(pk)
        depth = parcel.log_p - log_pk
        parcel.step(pk, log_pk)
        t_par_grid[k] = parcel.t
        tv_par_grid[k] = parcel.density_temperature()
        if k > 0:
            work = integrate_layer_buoyancy(work, nodes[k - 1][1], b_k, depth, thermo.rd)[0]
            work_grid[k] = work

    return ParcelProfileCurves(
        p_pa=p_grid,
        t_parcel_k=t_par_grid,
        tv_parcel_k=tv_par_grid,
        tv_env_k=tv_env_grid,
        buoyancy_k=buoy_grid,
        work_j_kg=work_grid,
        level_p_pa=np.asarray(levels.p, dtype=np.float64),
        level_buoyancy_k=np.asarray(levels.buoyancy, dtype=np.float64),
        candidates=tuple(levels.candidates),
        regions=tuple(levels.regions),
        p_launch_pa=p_parcel,
        p_lcl_pa=_entropy_conserving_lcl_pa(t_parcel, r_parcel, p_parcel, thermo),
        p_lfc_pa=float(ascent.p_lfc),
        p_outflow_pa=float(ascent.p_outflow),
        t_outflow_k=float(ascent.t_outflow),
        cape_j_kg=float(ascent.cape),
    )


class _BranchTrack:
    """One candidate LNB followed across consecutive scan pressures."""

    def __init__(self, n_points: int, p_lnb: float) -> None:
        self.work = np.full(n_points, np.nan)
        self.f = np.full(n_points, np.nan)
        self.p_outflow = np.full(n_points, np.nan)
        self.selected = np.zeros(n_points, dtype=bool)
        self.t_outflow: list[float] = []
        self.last_k = -99
        self.last_p_lnb = p_lnb


def _build_candidate_branches(
    p_seq: np.ndarray, cape_boundary: np.ndarray, cape_star: np.ndarray, ctx: ColumnContext
) -> tuple[CandidateBranchCurve, ...]:
    """Track candidate LNBs across ``p_seq`` and build continuous ``W_c(p)`` and ``F_c(p)``."""
    n_pts = len(p_seq)
    env, opts, thermo = ctx.env, ctx.opts, ctx.thermo
    tracks: list[_BranchTrack] = []
    for k in range(n_pts):
        pk = float(p_seq[k])
        p_launch = min(pk, float(env.p[0]))
        if p_launch <= max(ctx.es_sst, ctx.ev_surface):
            continue
        r_sat = calc_mixing_ratio(ctx.es_sst, p_launch, thermo)
        tv_surf = 0.5 * (float(env.Tv[0]) + density_temperature(ctx.sst, r_sat, r_sat, thermo))
        parcel = _Parcel(ctx.sst, r_sat, p_launch, opts.pseudo_adiabatic, thermo)

        claimed: set[int] = set()
        for cand in _lift_through_levels(parcel, env).candidates:
            # Continue the nearest live, unclaimed track within 0.20 in ln(p_lnb), else start one.
            best_t = -1
            best_dist = 0.20
            for t_i, trk in enumerate(tracks):
                if t_i in claimed or trk.last_k < k - 2:
                    continue
                dist = abs(math.log(cand.p_lnb_pa / trk.last_p_lnb))
                if dist < best_dist:
                    best_dist = dist
                    best_t = t_i
            if best_t == -1:
                best_t = len(tracks)
                tracks.append(_BranchTrack(n_pts, cand.p_lnb_pa))
            claimed.add(best_t)
            trk = tracks[best_t]
            trk.last_k = k
            trk.last_p_lnb = cand.p_lnb_pa
            trk.work[k] = cand.work_j_kg
            trk.p_outflow[k] = cand.p_lnb_pa
            trk.t_outflow.append(cand.t_outflow_k)
            trk.selected[k] = cand.is_selected

            # Candidate-branch residual F_c(p) = G_c(p) - p using BE02 pressure_drop() with
            # CAPE*(p) = max_j W_j(p) and candidate outflow temperature T_{O,c}(p):
            cape_b = float(cape_boundary[k]) if math.isfinite(cape_boundary[k]) else 0.0
            cape_s = max(0.0, cand.work_j_kg)
            if math.isfinite(cape_star[k]):
                cape_s = float(cape_star[k])
            rat = (ctx.sst / cand.t_outflow_k) if opts.dissipative_heating else 1.0
            status = PARCEL_TOP_TRUNCATED if cand.is_top_truncated else PARCEL_OK
            # Only the CAPEs, ``rat`` and ``tv_surface`` enter pressure_drop(); the outflow level
            # is recorded and the remaining RmwState fields (the LFCs) are fillers.
            outflow = (cand.t_outflow_k, cand.p_lnb_pa, math.nan, math.nan, status)
            state = RmwState(cape_b, cape_s, rat, tv_surf, *outflow, 0, True)
            g_c = pressure_drop(state, ctx.cape_ambient, ctx.p_msl, opts.ck_cd, thermo.rd, 0.5)
            trk.f[k] = g_c - pk

    # Keep tracks seen at least twice, ordered from shallow (high outflow pressure) to deep.
    valid = [trk for trk in tracks if int(np.sum(np.isfinite(trk.work))) >= 2]
    valid.sort(key=lambda trk: float(np.nanmedian(trk.p_outflow)), reverse=True)
    branches: list[CandidateBranchCurve] = []
    for i, trk in enumerate(valid):
        if len(valid) == 1:
            role = "single"
        elif i == 0:
            role = "shallow"
        else:
            role = "deep" if i == len(valid) - 1 else "mid"
        t_outflow = float(np.mean(trk.t_outflow))
        curves = (p_seq.copy(), trk.work, trk.f, trk.p_outflow, t_outflow, trk.selected, role)
        branches.append(CandidateBranchCurve(*curves))
    return tuple(branches)


class _ScanPoint(NamedTuple):
    """One residual evaluation, in ``FixedPointScanCurves`` field order (``nan`` where invalid)."""

    p_rmw_pa: float
    f_pa: float
    g_pa: float
    p_outflow_pa: float
    t_outflow_k: float
    cape_star_j_kg: float
    cape_boundary_j_kg: float


def _scan_point(p_rmw: float, f: float, g: float, state: RmwState) -> _ScanPoint:
    cape_star, cape_boundary = state.cape_saturated, state.cape_boundary
    return _ScanPoint(p_rmw, f, g, state.p_outflow, state.t_outflow, cape_star, cape_boundary)


def _bisect_outflow_jump(ctx: ColumnContext, prev: _ScanPoint, cur: _ScanPoint) -> list[_ScanPoint]:
    """Bisect an outflow-level jump between two scan points down to its two edges.

    Returns the high-pressure edge then the low-pressure edge, or ``[]`` when the outflow
    level does not jump between ``prev`` and ``cur`` or the residual stays continuous.
    """
    po_prev, po_cur = prev.p_outflow_pa, cur.p_outflow_pa
    both_finite = math.isfinite(po_prev) and math.isfinite(po_cur)
    if both_finite:
        is_jump = abs(math.log(po_cur / po_prev)) > 0.015
    else:
        is_jump = math.isfinite(po_prev) != math.isfinite(po_cur)
    if not (is_jump and math.isfinite(prev.f_pa) and math.isfinite(cur.f_pa)):
        return []

    p_a, p_b = cur.p_rmw_pa, prev.p_rmw_pa
    for _ in range(38):
        p_mid = 0.5 * (p_a + p_b)
        po_mid = _eval_ctx_residual(p_mid, ctx)[1].p_outflow
        if both_finite and math.isfinite(po_mid):
            on_prev_side = abs(po_mid - po_prev) < 0.25 * abs(po_cur - po_prev)
        else:
            on_prev_side = math.isfinite(po_mid) == math.isfinite(po_prev)
        if on_prev_side:
            p_b = p_mid
        else:
            p_a = p_mid
    f_a, state_a = _eval_ctx_residual(p_a, ctx)
    f_b, state_b = _eval_ctx_residual(p_b, ctx)
    if abs(f_b - f_a) > 1.0:
        return [
            _scan_point(p_b, f_b, f_b + p_b, state_b),
            _scan_point(p_a, f_a, f_a + p_a, state_a),
        ]
    return []


def _auto_scan_floor_pa(ctx: ColumnContext, options: PotentialIntensityOptions) -> float:
    """Choose a lower scan pressure that frames the returned equilibria (or hypercane turnover)."""
    msl, env = ctx.p_msl, ctx.env
    sounding: dict[str, Any] = {"p": env.p, "t": env.T, "mixing_ratio": env.R}
    solve = partial(
        potential_intensity, sst=ctx.sst, msl=msl, **sounding, thermo=ctx.thermo, diagnostics=True
    )
    res_u = solve(options=replace(options, equilibrium="upper"))
    res_l = solve(options=replace(options, equilibrium="lower"))
    if int(res_u.status) == int(PotentialIntensityStatus.HYPERCANE_NO_EQUILIBRIUM):
        return max(ctx.p_floor, 0.45 * msl)
    if res_l.ok and res_l.diagnostics is not None:
        drop = max(msl - float(res_l.diagnostics.p_rmw), 150.0)
        return msl - min(max(1.85 * drop, 320.0), msl - ctx.p_floor)
    return max(ctx.p_floor, msl - 2500.0)


def scan_fixed_point_curve(
    *,
    sst: float,
    msl: float,
    env: Environment,
    options: PotentialIntensityOptions = _DEFAULT_OPTIONS,
    thermo: ThermoConstants = EMANUEL_THERMO,
    p_min_scan_pa: float | None = None,
    n_points: int = 200,
) -> FixedPointScanCurves | None:
    """Scan ``F(p_rmw) = G(p_rmw) - p_rmw`` and candidate branches across ``[p_lo, msl]``."""
    if not (math.isfinite(sst) and math.isfinite(msl)) or len(env.p) < 2:
        return None
    if sst <= 100.0 or sst >= 373.15 or msl <= 0.0:
        return None
    es_sst = saturation_vapor_pressure(sst, thermo)
    ev_surf = vapor_pressure(float(env.R[0]), msl, thermo)
    if max(es_sst, ev_surf) >= min(msl, float(env.p[0])):
        return None
    asc_amb = lift_parcel_prepared(
        float(env.T[0]), float(env.R[0]), float(env.p[0]), env, options.pseudo_adiabatic, thermo
    )
    if asc_amb.status >= 20:
        return None
    kopts = options._to_kernel_options()
    p_floor = float(compute_p_floor(es_sst, ev_surf, env, kopts.p_rmw_min, thermo))
    if p_floor >= msl:
        return None
    cape_amb = float(asc_amb.cape)
    ctx = ColumnContext(sst, es_sst, ev_surf, env, cape_amb, msl, p_floor, kopts, thermo)
    if p_min_scan_pa is None:
        p_min_scan_pa = _auto_scan_floor_pa(ctx, options)

    grid: list[_ScanPoint] = []
    for p_rmw in np.linspace(msl, max(p_floor, float(p_min_scan_pa)), n_points).tolist():
        f_val, state = _eval_ctx_residual(p_rmw, ctx)
        if state.ok:
            g_val = pressure_drop(state, cape_amb, msl, kopts.ck_cd, thermo.rd, 0.5)
            grid.append(_scan_point(p_rmw, f_val, g_val, state))
        else:
            grid.append(_ScanPoint(p_rmw, *([math.nan] * 6)))

    # Insert the two bisected edges of every outflow-level jump between neighbouring grid points.
    points = grid[:1]
    jump_indices: list[int] = []
    for prev, cur in zip(grid, grid[1:], strict=False):
        edges = _bisect_outflow_jump(ctx, prev, cur)
        if edges:
            points.extend(edges)
            jump_indices.append(len(points) - 1)
        points.append(cur)

    curves = {
        name: np.array([point[i] for point in points], dtype=np.float64)
        for i, name in enumerate(_ScanPoint._fields)
    }
    branches = _build_candidate_branches(
        curves["p_rmw_pa"], curves["cape_boundary_j_kg"], curves["cape_star_j_kg"], ctx
    )
    jumps = np.asarray(jump_indices, dtype=np.int64)
    return FixedPointScanCurves(**curves, jump_indices=jumps, branches=branches)


@dataclass(frozen=True)
class _PlotContext:
    """Inputs, solver results, and parcel traces shared by the header and the four panels."""

    sst: float
    msl: float
    env: Environment
    options: PotentialIntensityOptions
    thermo: ThermoConstants
    status: PotentialIntensityStatus
    res_main: PotentialIntensityResult
    res_alt: PotentialIntensityResult | None
    primary: ParcelProfileCurves | None = None
    secondary: ParcelProfileCurves | None = None
    y_bot_hpa: float = math.nan
    y_top_hpa: float = math.nan

    @property
    def can_lift(self) -> bool:
        # prepare_sounding returns an empty environment for invalid observations.
        return self.env.p.size >= 2 and math.isfinite(self.sst) and math.isfinite(self.msl)

    def returned_states(self) -> list[tuple[str | None, PotentialIntensityResult]]:
        """Finite eyewall states to report, tagged ``A`` (upper) / ``B`` (lower) when two."""
        main, alt = self.res_main, self.res_alt
        if not main.ok:
            return []
        if alt is None or not alt.ok:
            return [(None, main)]
        upper, lower = (main, alt) if self.options.equilibrium == "upper" else (alt, main)
        return [("A", upper), ("B", lower)]

    def trace_from_eyewall(
        self, t_parcel: float, e_vapor: float, p_rmw: float
    ) -> ParcelProfileCurves | None:
        """Trace a parcel with vapor pressure ``e_vapor`` launched at ``min(p_rmw, p_surface)``."""
        p_launch = min(p_rmw, float(self.env.p[0]))
        if e_vapor < p_launch:
            return trace_parcel_profile(
                t_parcel=t_parcel,
                r_parcel=calc_mixing_ratio(e_vapor, p_launch, self.thermo),
                p_parcel=p_launch,
                env=self.env,
                pseudo_adiabatic=self.options.pseudo_adiabatic,
                thermo=self.thermo,
            )
        return None


class _ProfileData(NamedTuple):
    """The original observations, including levels discarded by the solver."""

    p_hpa: np.ndarray
    t_k: np.ndarray
    td_k: np.ndarray
    flagged_levels: list[tuple[np.ndarray, str, str]]


def _prepare_plot(
    fields: PIInputs, options: PotentialIntensityOptions, thermo: ThermoConstants
) -> tuple[_PlotContext, _ProfileData]:
    """Solve the sounding and prepare its observed and parcel profiles for plotting."""
    sst_f, msl_f = float(fields.sst.item()), float(fields.msl.item())
    p_arr, t_arr, h_arr = fields.p, fields.t, fields.humidity
    if p_arr.ndim != 1 or t_arr.shape != p_arr.shape or h_arr.shape != p_arr.shape:
        raise ValueError(
            "plot_sounding draws one column: 'p', 't' and the humidity must be 1D arrays of "
            f"equal length, got shapes {p_arr.shape}, {t_arr.shape} and {h_arr.shape}."
        )
    sounding = fields._replace(sst=sst_f, msl=msl_f)
    solve = partial(potential_intensity, **sounding.arguments(), thermo=thermo, diagnostics=True)
    res_main = solve(options=options)
    status = PotentialIntensityStatus(int(np.asarray(res_main.status).item()))
    multiple = _diagnostics(res_main).multiple_equilibria
    res_alt: PotentialIntensityResult | None = None
    if status == PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA or multiple:
        res_alt = solve(options=replace(options, equilibrium=_other_equilibrium(options)))

    # Retain the raw humidity for marking bad observations, even if a level
    # is eventually clipped by p_top or the missing-data policy.
    valid_p = p_arr[np.isfinite(p_arr) & (p_arr > 0.0)]
    if valid_p.size >= 2 and valid_p[0] < valid_p[-1]:
        p_arr, t_arr, h_arr = p_arr[::-1], t_arr[::-1], h_arr[::-1]
    r_arr = as_mixing_ratio(h_arr, fields.humidity_kind)
    columns = (np.ascontiguousarray(a) for a in (p_arr, t_arr, r_arr))
    k = options._to_kernel_options()
    env, _ = prepare_sounding(
        *columns,
        k.p_top,
        k.skip_subsurface_nans,
        k.zero_missing_upper_humidity,
        thermo,
        np.empty(0),
        False,
    )
    ctx = _PlotContext(sst_f, msl_f, env, options, thermo, status, res_main, res_alt)
    if ctx.can_lift:
        ctx = _trace_eyewall_profiles(ctx)

    p_hpa = p_arr / 100.0
    dewpoint = _dewpoint_from_mixing_ratio(p_arr, np.maximum(0.0, r_arr), thermo)
    fin_t, fin_h = np.isfinite(t_arr), np.isfinite(h_arr)
    flagged = [
        (p_hpa[~fin_t], FIG_RED, "Missing T (NaN)"),
        (p_hpa[fin_t & ~fin_h], FIG_ORANGE, "Missing q/r (NaN)"),
        (p_hpa[fin_h & (h_arr < 0.0)], "#7C3AED", "Unphysical q/r < 0"),
    ]
    profile = _ProfileData(p_hpa, t_arr, dewpoint, flagged)
    bottom, top = _pressure_limits(ctx, profile)
    return replace(ctx, y_bot_hpa=bottom, y_top_hpa=top), profile


def _trace_eyewall_profiles(ctx: _PlotContext) -> _PlotContext:
    """Trace each solution at its eyewall pressure, or the ambient parcel on failure."""
    es = saturation_vapor_pressure(ctx.sst, ctx.thermo)

    def trace(result: PotentialIntensityResult) -> ParcelProfileCurves | None:
        pressure = float(_diagnostics(result).p_rmw) if result.ok else ctx.msl
        profile = ctx.trace_from_eyewall(ctx.sst, es, pressure)
        return _mark_reported_outflow(profile, result) if result.ok else profile

    primary = trace(ctx.res_main)
    secondary = trace(ctx.res_alt) if ctx.res_alt is not None and ctx.res_alt.ok else None
    return replace(ctx, primary=primary, secondary=secondary)


def _pressure_limits(ctx: _PlotContext, profile: _ProfileData) -> tuple[float, float]:
    """Include the retained sounding, flagged observations and all reported outflows."""
    top = [50.0, ctx.options.p_top / 100.0]
    for levels, _, _ in profile.flagged_levels:
        top.extend(levels.tolist())
    if ctx.env.p.size:
        top.append(float(ctx.env.p[-1]) / 100.0)
    if ctx.primary is not None:
        top.append(ctx.primary.p_outflow_pa / 100.0)
        top.extend(c.p_lnb_pa / 100.0 for c in ctx.primary.candidates)
    if ctx.secondary is not None:
        top.append(ctx.secondary.p_outflow_pa / 100.0)
    highest = min(level for level in top if math.isfinite(level) and level > 0.0)

    p = profile.p_hpa
    observed = p[np.isfinite(p) & (p > 0.0)]
    bottom = [1025.0]
    if math.isfinite(ctx.msl):
        bottom.append(ctx.msl / 100.0 + 10.0)
    if observed.size:
        bottom.append(float(observed.max()) + 10.0)
    return max(bottom), max(1e-2, highest * 0.78)


def _mark_reported_outflow(
    prof: ParcelProfileCurves | None, res: PotentialIntensityResult
) -> ParcelProfileCurves | None:
    """Flag the candidate LNB of ``prof`` at the outflow that ``res`` reports.

    The trace starts at ``p_rmw``, the end of the final bracket with ``F >= 0``. At an outflow
    jump the two ends of that bracket select different candidates, and the reported state is
    that of the end with the smaller ``|F|``, which may be the other one. A reported state
    without buoyancy has no outflow, so no candidate of the trace is flagged for it.
    """
    if prof is None or not prof.candidates:
        return prof
    cands = prof.candidates
    p_out = float(res.p_outflow)
    if not (math.isfinite(p_out) and p_out > 0.0):
        if not any(c.is_selected for c in cands):
            return prof
        cleared = tuple(replace(c, is_selected=False) for c in cands)
        return replace(
            prof, candidates=cleared, p_outflow_pa=math.nan, t_outflow_k=math.nan, cape_j_kg=0.0
        )
    if len(cands) < 2:
        return prof
    best = min(range(len(cands)), key=lambda i: abs(math.log(cands[i].p_lnb_pa / p_out)))
    if cands[best].is_selected:
        return prof
    flagged = tuple(replace(c, is_selected=(i == best)) for i, c in enumerate(cands))
    return replace(
        prof,
        candidates=flagged,
        p_outflow_pa=cands[best].p_lnb_pa,
        t_outflow_k=cands[best].t_outflow_k,
        cape_j_kg=cands[best].work_j_kg,
    )


def _other_equilibrium(options: PotentialIntensityOptions) -> Literal["upper", "lower"]:
    return "lower" if options.equilibrium == "upper" else "upper"


def _diagnostics(res: PotentialIntensityResult) -> PotentialIntensityDiagnostics:
    assert res.diagnostics is not None  # plot_sounding always solves with diagnostics=True
    return res.diagnostics


def _is_root(diag: PotentialIntensityDiagnostics) -> bool:
    """``False`` for a jump state whose stored residual exceeds the root tolerance."""
    return bool(abs(diag.residual) <= _JUMP_RESIDUAL_TOL_PA)


def _status_badge_color(status: PotentialIntensityStatus) -> str:
    code = int(status)
    return next((color for codes, color in _BADGE_COLORS.items() if code in codes), FIG_NEG_INK)


def _plot_axes(fig: Any, ctx: _PlotContext) -> tuple[Any, Any, Any, Any, Any]:
    """Apply the same log-pressure scale and level markers to all three profiles."""
    from matplotlib.ticker import NullFormatter, NullLocator, ScalarFormatter

    margins = {"left": 0.048, "right": 0.985, "bottom": 0.095, "wspace": 0.19, "hspace": 0.16}
    ratios = {"height_ratios": [0.68, 1.32], "width_ratios": [1.16, 0.88, 0.88, 1.18]}
    top = 0.77 if len(ctx.returned_states()) == 2 else 0.80
    gs = fig.add_gridspec(2, 4, top=top, **margins, **ratios)
    ax_prof, ax_buoy, ax_work = (fig.add_subplot(gs[:, col]) for col in range(3))
    ax_wc = fig.add_subplot(gs[0, 3])
    ax_fp = fig.add_subplot(gs[1, 3], sharex=ax_wc)

    ptop_pa = ctx.options.p_top
    y_top_hpa, y_bot_hpa = ctx.y_top_hpa, ctx.y_bot_hpa
    yticks = [lv for lv in _PRESSURE_TICKS_HPA if y_top_hpa <= lv <= y_bot_hpa]
    for ax_y in (ax_prof, ax_buoy, ax_work):
        ax_y.set_yscale("log")
        ax_y.set_ylim(y_bot_hpa, y_top_hpa)
        _style_pgf_axis(ax_y)
        ax_y.set_yticks(yticks)
        ax_y.yaxis.set_major_formatter(ScalarFormatter())
        ax_y.yaxis.set_minor_locator(NullLocator())
        ax_y.yaxis.set_minor_formatter(NullFormatter())
        for yv in yticks:
            ax_y.axhline(yv, color=FIG_GRID, lw=0.6, zorder=0)
        if ptop_pa > 0.0:
            ax_y.axhline(ptop_pa / 100.0, color=FIG_GRAY, ls=(0, (4, 3)), lw=0.8, zorder=1)
    ax_buoy.tick_params(labelleft=False)
    ax_work.tick_params(labelleft=False)

    return ax_prof, ax_buoy, ax_work, ax_wc, ax_fp


def _style_pgf_axis(ax: Any, hide_x_labels: bool = False) -> None:
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(FIG_GRAY)
        ax.spines[side].set_linewidth(0.6)
    ax.tick_params(
        axis="both", colors=FIG_GRAY, labelsize=8.2, direction="out", length=3.0, width=0.6
    )
    if hide_x_labels:
        ax.tick_params(labelbottom=False)


def _add_legend(ax: Any, loc: str, *, always: bool = False) -> None:
    """Add the standard framed legend (by default only when some artist is labelled)."""
    if always or ax.get_legend_handles_labels()[0]:
        ax.legend(loc=loc, **_LEGEND_STYLE)


def _centered_note(ax: Any, text: str) -> None:
    font = {"fontsize": 9.0, "color": FIG_GRAY}
    ax.text(0.5, 0.5, text, transform=ax.transAxes, ha="center", va="center", **font)


def _annotate(ax: Any, text: str, xy: Any, offset: tuple[int, int], **style: Any) -> None:
    """Label the data point ``xy`` with ``text`` shifted by ``offset`` points."""
    ax.annotate(text, xy=xy, xytext=offset, textcoords="offset points", **style)


def _candidate_color(index: int, count: int) -> str:
    """Colour candidate LNBs from the lowest (blue) through grey to the highest (orange)."""
    if count == 1 or index == 0:
        return FIG_BLUE
    return FIG_ORANGE if index == count - 1 else FIG_GRAY


def _plot_candidate_marker(
    ax: Any, x: float, cand: ParcelCandidateLNB, color: str, hollow_mew: float, label: str | None
) -> None:
    """Mark a candidate LNB: filled for the selected (maximum-work) outflow, hollow otherwise."""
    face, edge, mew = (color, _WHITE, 0.9) if cand.is_selected else (_WHITE, color, hollow_mew)
    y = cand.p_lnb_pa / 100.0
    ax.plot([x], [y], "o", ms=6.0, mfc=face, mec=edge, mew=mew, zorder=7, label=label)


def _troposphere_cut_hpa(prof: ParcelProfileCurves, y_top_hpa: float, lnb_factor: float) -> float:
    """Lowest pressure (hPa) used to auto-scale an x-axis: 120 hPa or just above the top LNB."""
    p_cut = min(120.0, max(y_top_hpa, 1.0))
    if prof.candidates:
        p_cut = min(p_cut, min(c.p_lnb_pa for c in prof.candidates) / 100.0 * lnb_factor)
    return p_cut


def _draw_skewt_panel(
    ax: Any,
    ctx: _PlotContext,
    p_hpa: np.ndarray,
    t_k: np.ndarray,
    td_k: np.ndarray,
    flagged_levels: list[tuple[np.ndarray, str, str]],
) -> None:
    """Render Column 1: Skew-T / log-p environmental sounding and parcel density-temperature."""
    p_iso = np.geomspace(ctx.y_bot_hpa, ctx.y_top_hpa, 80)
    for tc_iso in range(-90, 95, 10):
        color, lw = (FIG_GRID, 0.65) if tc_iso % 20 == 0 else ("#EBEBEB", 0.45)
        ax.plot(_skew_x(float(tc_iso), p_iso), p_iso, color=color, lw=lw, zorder=0)

    fin_p = np.isfinite(p_hpa) & (p_hpa > 0.0)
    fin_t = np.isfinite(t_k) & fin_p
    fin_td = np.isfinite(td_k) & fin_p
    if np.any(fin_t):
        x_t = _skew_x(t_k[fin_t] - 273.15, p_hpa[fin_t])
        dots = {"ms": 3.4, "mec": _WHITE, "mew": 0.45}
        ax.plot(x_t, p_hpa[fin_t], "-o", color=FIG_INK, lw=1.4, **dots, label="Env T", zorder=4)
    if np.any(fin_td):
        x_td = _skew_x(td_k[fin_td] - 273.15, p_hpa[fin_td])
        ax.plot(x_td, p_hpa[fin_td], "-", color=FIG_TEAL, lw=1.3, label="Env Td", zorder=3)

    sst, msl = ctx.sst, ctx.msl
    if math.isfinite(sst) and sst > 150.0:
        p_sst = 1000.0
        if math.isfinite(msl) and msl > 0.0:
            p_sst = msl / 100.0
        elif np.any(fin_p):
            p_sst = float(p_hpa[fin_p][0])
        dot = {"ms": 6.5, "color": FIG_ORANGE, "mec": _WHITE, "mew": 1.0}
        label = f"SST ({sst - 273.15:.1f} °C)"
        ax.plot([_skew_x(sst - 273.15, p_sst)], [p_sst], "o", **dot, label=label, zorder=7)

    for levels, color, label in flagged_levels:
        for i, p_level in enumerate(levels):
            first = label if i == 0 else None
            ax.axhline(p_level, color=color, ls=":", lw=1.3, label=first, zorder=6)

    primary, secondary = ctx.primary, ctx.secondary
    if primary is not None:
        pp_hpa = primary.p_pa / 100.0
        x_env = _skew_x(primary.tv_env_k - 273.15, pp_hpa)
        x_par = _skew_x(primary.tv_parcel_k - 273.15, pp_hpa)
        ax.plot(x_env, pp_hpa, "--", color=FIG_GRAY, lw=0.9, label="Env Tv", zorder=3)

        # Shade buoyant (green) and non-buoyant (red) areas up to the highest candidate LNB.
        p_top_shade = min((c.p_lnb_pa for c in primary.candidates), default=0.0) / 100.0
        shade = pp_hpa >= p_top_shade - 1e-6
        if np.any(shade):
            y, x1, x2 = pp_hpa[shade], x_env[shade], x_par[shade]
            fill = {"alpha": 0.28, "interpolate": True, "lw": 0}
            ax.fill_betweenx(y, x1, x2, where=(x2 >= x1), color=FIG_GREEN, **fill)
            ax.fill_betweenx(y, x1, x2, where=(x2 < x1), color=FIG_RED, **fill)

        label = (
            "Parcel T_rho*" if secondary is None else f"Parcel T_rho ({ctx.options.equilibrium})"
        )
        ax.plot(x_par, pp_hpa, "-", color=FIG_BLUE, lw=1.6, label=label, zorder=5)
    if secondary is not None:
        pp_alt = secondary.p_pa / 100.0
        x_alt = _skew_x(secondary.tv_parcel_k - 273.15, pp_alt)
        label = f"Parcel T_rho ({_other_equilibrium(ctx.options)})"
        ax.plot(x_alt, pp_alt, "--", color=FIG_ORANGE, lw=1.4, label=label, zorder=5)

    # Frame the tropospheric part of every curve (ignoring cold, dry stratospheric tails).
    p_frame = max(70.0, ctx.y_top_hpa)
    curves = [
        (t_k, p_hpa, fin_t & (p_hpa >= p_frame)),
        (td_k, p_hpa, fin_td & (p_hpa >= 250.0) & (td_k >= 200.0)),
    ]
    for prof in (primary, secondary):
        if prof is not None:
            curves.append((prof.tv_parcel_k, prof.p_pa / 100.0, prof.p_pa / 100.0 >= p_frame))
    x_vals = [_skew_x(temp[keep] - 273.15, pres[keep]) for temp, pres, keep in curves if keep.any()]
    if x_vals:
        all_xs = np.concatenate(x_vals)
        ax.set_xlim(float(np.min(all_xs)) - 6.0, float(np.max(all_xs)) + 6.0)
    else:
        ax.set_xlim(-35.0, 42.0)

    ax.set_ylabel("pressure (hPa)", fontsize=9.0, fontweight="bold")
    ax.set_xlabel("Skewed Temperature (°C at 1000 hPa, skewed isotherms)", fontsize=8.8)
    ax.set_title("1. Sounding (Skew-T / log-p)", **_TITLE_STYLE)
    _add_legend(ax, "lower left", always=True)


def _label_region_work(ax: Any, reg: BuoyancyRegion) -> None:
    """Print a region's signed work (J/kg) inside its buoyancy polygon."""
    if reg.is_positive:
        x_lbl, ha, color = 0.42 * float(np.max(reg.buoyancy_k)), "center", FIG_POS_INK
    else:
        b_peak = float(np.min(reg.buoyancy_k))
        x_lbl = 0.55 if abs(b_peak) < 1.2 else max(0.35 * b_peak, b_peak + 0.35)
        ha, color = "left", FIG_NEG_INK
    halo = {"boxstyle": "round,pad=0.14", "facecolor": _WHITE, "alpha": 0.72, "edgecolor": "none"}
    font = {"fontsize": 7.8, "fontweight": "bold", "color": color}
    text = f"{reg.work_j_kg:+.0f}"
    ax.text(x_lbl, reg.p_mid_pa / 100.0, text, **font, ha=ha, va="center", bbox=halo, zorder=6)


def _draw_buoyancy_panel(ax: Any, ctx: _PlotContext) -> None:
    """Render Column 2: Parcel buoyancy ``b(p)`` (K) with signed region work fills & LNB markers."""
    primary, secondary = ctx.primary, ctx.secondary
    ax.axvline(0.0, color=FIG_GRAY, lw=0.75, zorder=1)
    ax.set_xlabel("buoyancy b(p) (K)", fontsize=8.8)
    ax.set_title("2. Parcel Buoyancy & Region Work", **_TITLE_STYLE)
    if primary is None:
        _centered_note(ax, f"Parcel ascent unavailable\n({ctx.status.name})")
        return

    for reg in primary.regions:
        fill = FIG_GREEN if reg.is_positive else FIG_RED
        y = reg.p_pa / 100.0
        ax.fill_betweenx(y, 0.0, reg.buoyancy_k, color=fill, alpha=0.32, lw=0, zorder=2)
        if abs(reg.work_j_kg) >= 8.0:
            _label_region_work(ax, reg)

    x, y = primary.level_buoyancy_k, primary.level_p_pa / 100.0
    label = "b(p) at levels" if secondary is None else f"b(p) ({ctx.options.equilibrium})"
    dots = {"ms": 3.3, "mec": _WHITE, "mew": 0.45}
    ax.plot(x, y, "-o", color=FIG_INK, lw=1.35, **dots, label=label, zorder=4)
    if secondary is not None:
        x, y = secondary.level_buoyancy_k, secondary.level_p_pa / 100.0
        label = f"b(p) ({_other_equilibrium(ctx.options)})"
        ax.plot(x, y, "--", color=FIG_ORANGE, lw=1.25, label=label, zorder=4)

    placed_hpa: list[float] = []
    for i, cand in enumerate(primary.candidates):
        color = _candidate_color(i, len(primary.candidates))
        _plot_candidate_marker(ax, 0.0, cand, color, hollow_mew=1.5, label=None)
        p_c_hpa = cand.p_lnb_pa / 100.0
        crowded = any(abs(math.log(p_c_hpa / prev_p)) < 0.10 for prev_p in placed_hpa)
        placed_hpa.append(p_c_hpa)
        if cand.is_selected:
            offset, ha, va = (5, 2), "left", "bottom"
        elif crowded:
            offset, ha, va = (-5, 0), "right", "center"
        else:
            offset, ha, va = (5, -2), "left", "top"
        weight, ink = ("bold", FIG_INK) if cand.is_selected else ("normal", FIG_GRAY)
        font = {"fontsize": 7.3, "fontweight": weight, "color": ink}
        text = f"Wc={cand.work_j_kg:.0f}"
        _annotate(ax, text, (0.0, p_c_hpa), offset, **font, va=va, ha=ha, zorder=8)

    p_cut = _troposphere_cut_hpa(primary, ctx.y_top_hpa, 0.85)
    b_lo, b_hi = -2.5, 3.5
    for prof in (primary, secondary):
        if prof is not None:
            keep = prof.p_pa / 100.0 >= p_cut
            b_sub = prof.buoyancy_k[keep] if np.any(keep) else prof.buoyancy_k
            b_lo = min(b_lo, float(np.min(b_sub)) - 1.2)
            b_hi = max(b_hi, float(np.max(b_sub)) + 2.2)
    ax.set_xlim(max(-16.0, b_lo), b_hi)
    _add_legend(ax, "lower right")


def _draw_work_panel(ax: Any, ctx: _PlotContext) -> None:
    """Render Column 3: Cumulative buoyancy work ``W(p)`` (J/kg) matching ``CAPE*``."""
    primary, secondary = ctx.primary, ctx.secondary
    ax.axvline(0.0, color=FIG_GRAY, lw=0.75, zorder=1)
    ax.set_xlabel("running work W(p) (J/kg)", fontsize=8.8)
    ax.set_title("3. Cumulative Buoyancy Work", **_TITLE_STYLE)
    if primary is None:
        _centered_note(ax, f"Work unavailable\n({ctx.status.name})")
        return

    pp_hpa = primary.p_pa / 100.0
    label = "W*(p)" if secondary is None else f"W*(p) ({ctx.options.equilibrium})"
    ax.plot(primary.work_j_kg, pp_hpa, "-", color=FIG_BLUE, lw=1.9, label=label, zorder=4)
    max_w_seen = max(50.0, float(np.max(primary.work_j_kg)), primary.cape_j_kg)
    for i, cand in enumerate(primary.candidates):
        color = _candidate_color(i, len(primary.candidates))
        cand_label = f"CAPE* = {cand.work_j_kg:.0f}" if cand.is_selected else None
        _plot_candidate_marker(ax, cand.work_j_kg, cand, color, hollow_mew=1.4, label=cand_label)

    diag = _diagnostics(ctx.res_main)
    if diag.cape_boundary > 0.0:  # boundary-layer parcel W_b(p) launched at the eyewall
        ev_surf = vapor_pressure(float(ctx.env.R[0]), ctx.msl, ctx.thermo)
        p_rmw = float(diag.p_rmw) if math.isfinite(diag.p_rmw) else ctx.msl
        prof_bnd = ctx.trace_from_eyewall(float(ctx.env.T[0]), ev_surf, p_rmw)
        if prof_bnd is not None:
            x, y = prof_bnd.work_j_kg, prof_bnd.p_pa / 100.0
            label = f"W_b (CAPE_b={prof_bnd.cape_j_kg:.0f})"
            ax.plot(x, y, ":", color=FIG_TEAL, lw=1.6, label=label, zorder=3)
            max_w_seen = max(max_w_seen, prof_bnd.cape_j_kg)

    if secondary is not None:
        alt = _other_equilibrium(ctx.options)
        alt_color = FIG_ORANGE if ctx.options.equilibrium == "upper" else FIG_BLUE
        x, y = secondary.work_j_kg, secondary.p_pa / 100.0
        ax.plot(x, y, "--", color=alt_color, lw=1.5, label=f"W*(p) ({alt})", zorder=5)
        for cand in secondary.candidates:
            if cand.is_selected:
                cand_label = f"CAPE* ({alt}) = {cand.work_j_kg:.0f}"
                _plot_candidate_marker(ax, cand.work_j_kg, cand, alt_color, 1.4, cand_label)
        max_w_seen = max(max_w_seen, secondary.cape_j_kg)

    keep = pp_hpa >= _troposphere_cut_hpa(primary, ctx.y_top_hpa, 0.88)
    w_lo_trop = float(np.min(primary.work_j_kg[keep])) if np.any(keep) else -50.0
    w_hi = max(80.0, max_w_seen * 1.18)
    ax.set_xlim(max(-0.55 * w_hi, min(-20.0, w_lo_trop * 1.15)), w_hi)
    _add_legend(ax, "lower right")


def _index_runs(mask: np.ndarray) -> list[np.ndarray]:
    """Split the ``True`` positions of ``mask`` into runs of consecutive indices."""
    idx = np.flatnonzero(mask)
    if len(idx) == 0:
        return []
    return np.split(idx, np.where(np.diff(idx) > 1)[0] + 1)


def _plot_branch_curves(
    ax: Any,
    branches: tuple[CandidateBranchCurve, ...],
    values: Callable[[CandidateBranchCurve], np.ndarray],
    lw_thin: float,
    lw_selected: float,
    labelled: bool = False,
) -> None:
    """Draw each candidate branch thin where unselected and thick along its selected runs."""
    for br in branches:
        color, alpha_unselected = _BRANCH_STYLES.get(br.role, _BRANCH_STYLE_DEFAULT)
        x, y = br.p_rmw_pa / 100.0, values(br)
        finite = np.isfinite(br.work_j_kg)
        ax.plot(x[finite], y[finite], color=color, lw=lw_thin, alpha=alpha_unselected, zorder=2)
        name = br.role if br.role in ("shallow", "deep") else "selected"
        for i, run in enumerate(_index_runs(br.selected_mask & finite)):
            label = f"{name} ({br.t_outflow_k:.0f} K)" if labelled and i == 0 else None
            ax.plot(x[run], y[run], color=color, lw=lw_selected, label=label, zorder=4)


def _draw_tie_inset(
    ax_fp: Any, ctx: _PlotContext, fp_curves: FixedPointScanCurves, f_scale: float
) -> None:
    """Zoom on the outflow tie nearest ``F = 0`` when it is a compact sign-changing jump."""
    p_rmw_hpa = fp_curves.p_rmw_pa / 100.0
    f_pa = fp_curves.f_pa
    x_left_hpa = float(p_rmw_hpa[0])
    total_x_span = abs(x_left_hpa - float(p_rmw_hpa[-1]))
    if not (len(fp_curves.jump_indices) > 0 and total_x_span > 2.0):
        return

    best_j = int(min(fp_curves.jump_indices, key=lambda j: min(abs(f_pa[j - 1]), abs(f_pa[j]))))
    f1_j = float(f_pa[best_j - 1]) * f_scale
    f2_j = float(f_pa[best_j]) * f_scale
    y_lo, y_hi = ax_fp.get_ylim()
    p_tie = 0.5 * (float(p_rmw_hpa[best_j - 1]) + float(p_rmw_hpa[best_j]))

    # Half-width: a few local jump sizes, widened to show both equilibria when they are close.
    dx_hpa = max(1.0, 2.2 * (abs(f2_j - f1_j) / (100.0 * f_scale)))
    if ctx.res_alt is not None:
        p_main, p_alt = _diagnostics(ctx.res_main).p_rmw, _diagnostics(ctx.res_alt).p_rmw
        sep = abs(p_main - p_alt) / 100.0
        if sep <= 0.25 * total_x_span:
            dx_hpa = max(dx_hpa, 1.55 * sep)
    dx_hpa = min(dx_hpa, 0.22 * total_x_span, max(0.5, p_tie - 1.0))

    states = [(tag, _diagnostics(res)) for tag, res in ctx.returned_states()]
    for _, diag in states:  # never let the inset at axes [0.52..0.97, 0.08..0.49] hide a marker
        fx_norm = (x_left_hpa - diag.p_rmw / 100.0) / total_x_span
        fy_norm = (diag.residual * f_scale - y_lo) / max(1e-9, y_hi - y_lo)
        if 0.48 <= fx_norm <= 0.99 and 0.04 <= fy_norm <= 0.54:
            return
    if not (f1_j * f2_j <= 0.0 and abs(f2_j - f1_j) < 0.22 * abs(y_hi - y_lo)):
        return

    ax = ax_fp.inset_axes([0.52, 0.08, 0.45, 0.41])
    ax.set_facecolor(_WHITE)
    for spine in ax.spines.values():
        spine.set_color(FIG_GRAY)
        spine.set_linewidth(0.6)
    ax.tick_params(axis="both", colors=FIG_GRAY, labelsize=6.8, length=2.2, width=0.5)
    ax.axhline(0.0, color=FIG_GRAY, lw=0.7, zorder=1)
    ax.axvline(p_tie, color=FIG_GRID, lw=0.7, zorder=1)
    _plot_branch_curves(ax, fp_curves.branches, lambda br: br.f_pa * f_scale, 0.8, 1.8)
    x_jump = [p_rmw_hpa[best_j - 1], p_rmw_hpa[best_j]]
    ax.plot(x_jump, [f1_j, f2_j], "--", color=FIG_GRAY, lw=0.85, zorder=3)
    for tag, diag in states:
        px, fy = diag.p_rmw / 100.0, diag.residual * f_scale
        if tag is None:
            shape, color = ("o", FIG_INK) if _is_root(diag) else ("D", FIG_ORANGE)
            ax.plot([px], [fy], shape, ms=4.8, color=color, mec=_WHITE, mew=0.8, zorder=8)
        elif abs(px - p_tie) <= dx_hpa:
            ax.plot([px], [fy], "o", ms=4.8, color=FIG_INK, mec=_WHITE, mew=0.7, zorder=8)
            font = {"fontsize": 7.2, "fontweight": "bold", "color": FIG_INK}
            _annotate(ax, tag, (px, fy), (-4, 4), **font, zorder=9)
    ax.set_xlim(p_tie + dx_hpa, p_tie - dx_hpa)
    ylo_i = min(f1_j, f2_j, 0.0)
    yhi_i = max(f1_j, f2_j, 0.0)
    ypad_i = max(0.15 * f_scale * 100.0, 0.45 * abs(yhi_i - ylo_i))
    ax.set_ylim(ylo_i - ypad_i, yhi_i + ypad_i)
    ax.set_title("zoom at tie", fontsize=7.0, color=FIG_GRAY, pad=2.0)


def _draw_branches_panel(
    ax_wc: Any, ax_fp: Any, ctx: _PlotContext, fp_curves: FixedPointScanCurves | None
) -> None:
    """Render Column 4: Stacked candidate work ``W_c(p)`` and residual ``F_c(p)`` panels."""
    _style_pgf_axis(ax_wc, hide_x_labels=True)
    _style_pgf_axis(ax_fp)
    ax_wc.set_title("4. Candidate Branches & Fixed-Point Residual", **_TITLE_STYLE)
    if fp_curves is None or not np.any(np.isfinite(fp_curves.f_pa)):
        badge_col = _status_badge_color(ctx.status)
        ax_wc.set_xticks([])
        ax_wc.set_yticks([])
        text = f"Fixed-point scan skipped\nPotentialIntensityStatus.{ctx.status.name}"
        box = {"boxstyle": "round,pad=0.5", "facecolor": "#f8fafc", "edgecolor": badge_col}
        font = {"fontsize": 9.8, "fontweight": "bold", "color": badge_col}
        centered = {"transform": ax_fp.transAxes, "ha": "center", "va": "center"}
        ax_fp.text(0.5, 0.65, text, **centered, **font, bbox=box)
        ax_fp.set_xlabel("candidate eyewall pressure p_rmw (hPa)", fontsize=8.8)
        return

    p_rmw_hpa = fp_curves.p_rmw_pa / 100.0
    use_pa_units = float(np.nanmax(np.abs(fp_curves.f_pa))) < 250.0
    f_scale, f_unit = (1.0, "Pa") if use_pa_units else (0.01, "hPa")
    f_plot = fp_curves.f_pa * f_scale

    for ax, lw in ((ax_wc, 0.55), (ax_fp, 0.75)):
        ax.axhline(0.0, color=FIG_GRAY, lw=lw, zorder=1)
        ax.grid(axis="y", color=FIG_GRID, lw=0.5)
    for j_i, j_idx in enumerate(fp_curves.jump_indices):
        p_tie_hpa = 0.5 * (float(p_rmw_hpa[j_idx - 1]) + float(p_rmw_hpa[j_idx]))
        ax_wc.axvline(p_tie_hpa, color=FIG_GRID, lw=0.8, zorder=1)
        ax_fp.axvline(p_tie_hpa, color=FIG_GRID, lw=0.8, zorder=1)
        if j_i == 0:
            font = {"fontsize": 7.8, "color": FIG_INK, "va": "top", "ha": "left"}
            ax_wc.text(p_tie_hpa, 0.96, " tie", transform=ax_wc.get_xaxis_transform(), **font)

    if fp_curves.branches:
        branches = fp_curves.branches
        _plot_branch_curves(ax_wc, branches, lambda br: br.work_j_kg, 0.9, 2.0)
        _plot_branch_curves(ax_fp, branches, lambda br: br.f_pa * f_scale, 0.9, 2.0, labelled=True)
        cape_b = fp_curves.cape_boundary_j_kg
        if np.any(cape_b > 1.0):
            ax_wc.plot(p_rmw_hpa, cape_b, ":", color=FIG_TEAL, lw=1.3, label="CAPE_b", zorder=3)
    else:
        ax_fp.plot(p_rmw_hpa, f_plot, color=FIG_BLUE, lw=2.0, label="F(p_rmw)", zorder=4)
    for j_idx in fp_curves.jump_indices:
        x_jump = [p_rmw_hpa[j_idx - 1], p_rmw_hpa[j_idx]]
        y_jump = [f_plot[j_idx - 1], f_plot[j_idx]]
        ax_fp.plot(x_jump, y_jump, "-", color=FIG_GRAY, lw=0.85, zorder=3)

    # Always draw markers at their actual stored residual (never force 0.0 on jump states).
    for tag, res in ctx.returned_states():
        diag = _diagnostics(res)
        is_root = _is_root(diag)
        px, fy = diag.p_rmw / 100.0, diag.residual * f_scale
        if tag is None:
            shape, color = ("o", FIG_INK) if is_root else ("D", FIG_ORANGE)
            label = f"{'root' if is_root else 'jump state'} ({px:.2f} hPa)"
            dot = {"ms": 6.0, "color": color, "mec": _WHITE, "mew": 0.9}
            ax_fp.plot([px], [fy], shape, **dot, label=label, zorder=8)
        else:
            shape, color = ("o", FIG_INK) if is_root else ("s", FIG_NEG_INK)
            ax_fp.plot([px], [fy], shape, ms=6.2, color=color, mec=_WHITE, mew=0.9, zorder=8)
            font = {"fontsize": 8.8, "fontweight": "bold", "color": color}
            _annotate(ax_fp, tag if is_root else f"{tag}*", (px, fy), (-6, 6), **font, zorder=9)

    fin_cs = fp_curves.cape_star_j_kg[np.isfinite(fp_curves.cape_star_j_kg)]
    if len(fin_cs) > 0:
        w_top = max(50.0, float(np.max(fin_cs)) * 1.15)
        ax_wc.set_ylim(min(-0.22 * w_top, float(np.min(fin_cs)) - 0.08 * w_top), w_top)
    fin_f = f_plot[np.isfinite(fp_curves.f_pa)]
    f_lo, f_hi = float(np.min(fin_f)), float(np.max(fin_f))
    pad_f = max(0.5, 0.14 * (f_hi - f_lo))
    ax_fp.set_ylim(min(-pad_f, f_lo - pad_f), max(pad_f, f_hi + pad_f))

    ax_wc.set_xlim(float(p_rmw_hpa[0]), float(p_rmw_hpa[-1]))
    ax_wc.set_ylabel("work W_c (J/kg)", fontsize=8.6)
    ax_fp.set_ylabel(f"F_c(p) = G_c(p) - p ({f_unit})", fontsize=8.6)
    ax_fp.set_xlabel("candidate eyewall pressure p_rmw (hPa, decreasing →)", fontsize=8.8)
    _add_legend(ax_fp, "upper left")
    if ctx.status == PotentialIntensityStatus.OK_OUTFLOW_AMBIGUOUS or ctx.res_alt is not None:
        _draw_tie_inset(ax_fp, ctx, fp_curves, f_scale)


def _outflow_text(res: PotentialIntensityResult) -> str:
    po_s = f"{res.p_outflow / 100.0:.1f} hPa" if math.isfinite(res.p_outflow) else "NaN"
    to_s = f"{res.t_outflow:.1f} K" if math.isfinite(res.t_outflow) else "NaN"
    return f"{po_s} ({to_s})"


def _draw_header(fig: Any, ctx: _PlotContext, title: str | None, subtitle: str | None) -> None:
    """Write the title, status badge, inputs / options line, and returned solution line(s)."""
    x0, sst, msl, options = 0.048, ctx.sst, ctx.msl, ctx.options
    badge_col = _status_badge_color(ctx.status)
    hdr_title = title or "Bister & Emanuel (2002) Potential Intensity Sounding Diagnostics"
    fig.text(x0, 0.955, hdr_title, fontsize=12.2, fontweight="bold", color=FIG_INK, va="top")
    badge = {"boxstyle": "round,pad=0.35", "facecolor": badge_col, "edgecolor": "none"}
    font = {"fontsize": 9.8, "fontweight": "bold", "color": _WHITE}
    fig.text(0.985, 0.955, ctx.status.name, **font, va="top", ha="right", bbox=badge)
    if subtitle:
        fig.text(x0, 0.920, subtitle, fontsize=9.0, color=FIG_GRAY, va="top")

    sst_txt = f"{sst - 273.15:.2f} °C ({sst:.2f} K)" if math.isfinite(sst) else f"{sst}"
    msl_txt = f"{msl / 100.0:.2f} hPa" if math.isfinite(msl) else f"{msl}"
    opt_txt = (
        f"Ck/Cd={options.ck_cd:g}, pseudo={options.pseudo_adiabatic}, "
        f"diss_heat={options.dissipative_heating}, p_top={float(options.p_top) / 100.0:g} hPa"
    )
    if options.sst_min is not None:
        opt_txt += f", sst_min={options.sst_min:.2f} K"
    if options.subsurface_nans != "reject":
        opt_txt += f", subsurface_nans={options.subsurface_nans}"
    if options.missing_upper_humidity != "reject":
        opt_txt += f", missing_upper_humidity={options.missing_upper_humidity}"
    inputs_txt = f"SST = {sst_txt}   |   MSL = {msl_txt}   |   Options: {opt_txt}"
    y_inputs = 0.892 if subtitle else 0.916
    fig.text(x0, y_inputs, inputs_txt, fontsize=8.6, color=FIG_GRAY, va="top")

    y_sol = 0.858 if subtitle else 0.880
    bold = {"fontweight": "bold", "va": "top"}
    states = ctx.returned_states()
    if len(states) == 2:
        labels = (("A (shallow, upper p)", FIG_BLUE), ("B (deep, lower p)", FIG_ORANGE))
        for i, ((_, res), (name, color)) in enumerate(zip(states, labels, strict=True)):
            d = _diagnostics(res)
            line_s = (
                f"{'Solution' if _is_root(d) else 'Returned state'} {name}:   "
                f"Vmax = {res.vmax:.2f} m/s  |  "
                f"Pmin = {res.pmin / 100.0:.2f} hPa  |  "
                f"P_rmw = {d.p_rmw / 100.0:.2f} hPa  |  Outflow = {_outflow_text(res)}  |  "
                f"CAPE* = {d.cape_star:.1f} J/kg, CAPE_b = {d.cape_boundary:.1f} J/kg  |  "
                f"|F| = {abs(d.residual):.2e} Pa"
            )
            fig.text(x0, y_sol - 0.026 * i, line_s, fontsize=8.6, color=color, **bold)
    elif states:
        res, d = ctx.res_main, _diagnostics(ctx.res_main)
        line_s = (
            f"Vmax = {res.vmax:.2f} m/s   |   Pmin = {res.pmin / 100.0:.2f} hPa   |   "
            f"P_rmw = {d.p_rmw / 100.0:.2f} hPa   |   Outflow = {_outflow_text(res)}   |   "
            f"CAPE* = {d.cape_star:.1f} J/kg, CAPE_b = {d.cape_boundary:.1f} J/kg, "
            f"CAPE_amb = {d.cape_ambient:.1f} J/kg   |   "
            f"|F| = {abs(d.residual):.2e} Pa ({d.evaluations} evals)"
        )
        fig.text(x0, y_sol, line_s, fontsize=8.8, color=FIG_INK, **bold)
    else:
        name = ctx.status.name
        line_s = f"No finite eyewall equilibrium returned ({name} -> all float outputs NaN)"
        fig.text(x0, y_sol, line_s, fontsize=8.8, color=badge_col, **bold)


__all__ = [
    "BuoyancyRegion",
    "CandidateBranchCurve",
    "FixedPointScanCurves",
    "ParcelCandidateLNB",
    "ParcelProfileCurves",
    "plot_sounding",
    "scan_fixed_point_curve",
    "trace_parcel_profile",
]
