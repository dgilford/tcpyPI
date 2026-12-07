"""Standardized Skew-T, buoyancy-work, and multi-branch fixed-point diagnostics for tcpyPI."""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from typing import Any

import numpy as np

from ._batch import (
    _JUMP_RESIDUAL_TOL_PA,
    RmwState,
    _eval_pressure_residual,
    compute_p_floor,
    pressure_drop,
)
from ._potential_intensity import (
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
from .units import unwrap_pint_inputs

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

_SKEW_GAMMA_K = 30.0  # Skew-T horizontal shear: T_C + 30 * ln(1000 hPa / p_hPa)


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


def _dewpoint_from_mixing_ratio(
    p_pa: np.ndarray, r_kg: np.ndarray, thermo: ThermoConstants
) -> np.ndarray:
    """Invert Bolton (1980) saturation vapor pressure for environmental dewpoint (K)."""
    td = np.full_like(p_pa, np.nan, dtype=np.float64)
    for i in range(len(p_pa)):
        pv = float(p_pa[i])
        rv = float(r_kg[i])
        if math.isfinite(pv) and math.isfinite(rv) and pv > 0.0 and rv > 0.0:
            ev = rv * pv / (thermo.eps + rv)
            if 0.0 < ev < pv:
                ln_ratio = math.log(ev / thermo.es0)
                denom = thermo.bolton_a - ln_ratio
                if denom > 0.0:
                    td[i] = thermo.t_freeze + thermo.bolton_b * ln_ratio / denom
    return td


def _entropy_conserving_lcl_pa(
    t_parcel: float, r_parcel: float, p_parcel: float, thermo: ThermoConstants
) -> float:
    """Find lifting condensation level pressure (Pa) where ``s_parcel == s_sat(T_sat(r, p), p)``."""
    if not (math.isfinite(t_parcel) and math.isfinite(r_parcel) and math.isfinite(p_parcel)):
        return math.nan
    if r_parcel <= 0.0 or p_parcel <= 0.0:
        return math.nan
    es0 = saturation_vapor_pressure(t_parcel, thermo)
    ev0 = vapor_pressure(r_parcel, p_parcel, thermo)
    if ev0 >= es0:
        return p_parcel
    s_parcel = total_entropy(t_parcel, r_parcel, p_parcel, thermo)
    lo = 1.0
    hi = p_parcel
    for _ in range(52):
        mid = 0.5 * (lo + hi)
        ev_m = vapor_pressure(r_parcel, mid, thermo)
        if ev_m <= 0.0 or ev_m >= mid:
            lo = mid
            continue
        ler = math.log(ev_m / thermo.es0)
        denom = thermo.bolton_a - ler
        if denom <= 0.0:
            lo = mid
            continue
        t_sat = thermo.t_freeze + thermo.bolton_b * ler / denom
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


def _parcel_level_buoyancies_and_candidates(
    t_parcel: float,
    r_parcel: float,
    p_parcel: float,
    env: Environment,
    pseudo_adiabatic: bool,
    thermo: ThermoConstants,
) -> tuple[
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    list[ParcelCandidateLNB],
    list[BuoyancyRegion],
]:
    """Compute sounding-level parcel state, buoyancies, candidate LNBs, and work polygons."""
    nlvl = len(env.p)
    jmin = nlvl
    for j in range(nlvl):
        if env.p[j] <= p_parcel:
            jmin = j
            break
    if jmin == nlvl:
        empty = np.empty(0, dtype=np.float64)
        return empty, empty, empty, empty, empty, [], []

    log_pp = math.log(p_parcel)
    s_parcel = total_entropy(t_parcel, r_parcel, p_parcel, thermo)
    kappa_dry = thermo.rd / thermo.cpd
    kappa_moist = (thermo.rd + r_parcel * thermo.rv) / (thermo.cpd + r_parcel * thermo.cpv)

    tv_pp = float(env.Tv[jmin])
    t_lower = float(env.T[jmin])
    if jmin > 0:
        w = (log_pp - float(env.log_p[jmin])) / (
            float(env.log_p[jmin - 1]) - float(env.log_p[jmin])
        )
        tv_pp += w * (float(env.Tv[jmin - 1]) - float(env.Tv[jmin]))
        t_lower += w * (float(env.T[jmin - 1]) - float(env.T[jmin]))

    t_launch, r_vap_launch, _ = equilibrate_parcel_launch(
        t_parcel, r_parcel, p_parcel, s_parcel, thermo
    )
    r_tot0 = r_vap_launch if pseudo_adiabatic else r_parcel
    tv_p0 = density_temperature(t_launch, r_tot0, r_vap_launch, thermo)
    b0 = tv_p0 - tv_pp

    lvl_p_list = [p_parcel]
    lvl_b_list = [b0]
    lvl_tp_list = [t_launch]
    lvl_tvp_list = [tv_p0]
    lvl_tve_list = [tv_pp]

    t_prev, r_prev, lp_prev = t_launch, r_vap_launch, log_pp
    b_lower = b0
    log_p_lower = log_pp
    work = 0.0
    cape_max = 0.0
    raw_cands: list[tuple[float, float, float, bool]] = []

    poly_nodes_p = [p_parcel]
    poly_nodes_b = [b0]

    for j in range(jmin, nlvl):
        pj = float(env.p[j])
        log_pj = float(env.log_p[j])
        if pj == p_parcel:
            t_lower = float(env.T[j])
            continue

        tg, rg, ok = step_parcel_level(
            pj,
            log_pj,
            t_parcel,
            r_parcel,
            p_parcel,
            log_pp,
            s_parcel,
            kappa_dry,
            kappa_moist,
            t_prev,
            r_prev,
            lp_prev,
            thermo,
        )
        if not ok:
            break
        t_prev, r_prev, lp_prev = tg, rg, log_pj

        r_tot = rg if pseudo_adiabatic else r_parcel
        tv_p = density_temperature(tg, r_tot, rg, thermo)
        tv_e = float(env.Tv[j])
        b_upper = tv_p - tv_e
        depth = log_p_lower - log_pj

        if (b_lower > 0.0 and b_upper < 0.0) or (b_lower < 0.0 and b_upper > 0.0):
            frac = b_lower / (b_lower - b_upper)
            p_cross = pj * math.exp((1.0 - frac) * depth)
            poly_nodes_p.append(p_cross)
            poly_nodes_b.append(0.0)

        work_next, peak, frac_lnb = integrate_layer_buoyancy(
            work, b_lower, b_upper, depth, thermo.rd
        )
        if not math.isnan(frac_lnb):
            p_lnb = pj * math.exp((1.0 - frac_lnb) * depth)
            t_out = t_lower + frac_lnb * (float(env.T[j]) - t_lower)
            if peak > 0.0:
                raw_cands.append((p_lnb, t_out, peak, False))
            if peak > cape_max:
                cape_max = peak

        work = work_next
        lvl_p_list.append(pj)
        lvl_b_list.append(b_upper)
        lvl_tp_list.append(tg)
        lvl_tvp_list.append(tv_p)
        lvl_tve_list.append(tv_e)
        poly_nodes_p.append(pj)
        poly_nodes_b.append(b_upper)

        log_p_lower = log_pj
        b_lower = b_upper
        t_lower = float(env.T[j])

    if b_lower > 0.0 and work > 0.0:
        raw_cands.append((float(env.p[nlvl - 1]), t_lower, work, True))
        if work > cape_max:
            cape_max = work

    best_idx = -1
    best_w = 0.0
    for idx, (_pl, _to, wk, _tr) in enumerate(raw_cands):
        if wk > best_w:
            best_w = wk
            best_idx = idx

    cands = [
        ParcelCandidateLNB(
            p_lnb_pa=pl,
            t_outflow_k=to,
            work_j_kg=wk,
            is_top_truncated=tr,
            is_selected=(i == best_idx),
        )
        for i, (pl, to, wk, tr) in enumerate(raw_cands)
    ]

    regions: list[BuoyancyRegion] = []
    if cands:
        p_highest_lnb = min(c.p_lnb_pa for c in cands)
        cur_p: list[float] = [poly_nodes_p[0]]
        cur_b: list[float] = [poly_nodes_b[0]]

        def _flush_seg(seg_p: list[float], seg_b: list[float]) -> None:
            if len(seg_p) < 2:
                return
            arr_p = np.asarray(seg_p, dtype=np.float64)
            arr_b = np.asarray(seg_b, dtype=np.float64)
            max_abs = float(np.max(np.abs(arr_b)))
            if max_abs < 1e-9:
                return
            is_pos = float(np.sum(arr_b)) >= 0.0
            dln = np.log(arr_p[:-1]) - np.log(arr_p[1:])
            w_reg = float(np.sum(0.5 * thermo.rd * dln * (arr_b[:-1] + arr_b[1:])))
            weights = np.abs(arr_b[:-1] + arr_b[1:]) * dln
            tot_wt = float(np.sum(weights))
            if tot_wt > 0.0:
                lp_mid = float(
                    np.sum(0.5 * (np.log(arr_p[:-1]) + np.log(arr_p[1:])) * weights) / tot_wt
                )
                p_mid = math.exp(lp_mid)
            else:
                p_mid = math.sqrt(arr_p[0] * arr_p[-1])
            regions.append(
                BuoyancyRegion(
                    is_positive=is_pos,
                    p_pa=arr_p,
                    buoyancy_k=arr_b,
                    work_j_kg=w_reg,
                    p_mid_pa=p_mid,
                )
            )

        for m in range(1, len(poly_nodes_p)):
            pm = poly_nodes_p[m]
            bm = poly_nodes_b[m]
            if pm < p_highest_lnb - 1e-7:
                break
            cur_p.append(pm)
            cur_b.append(bm)
            if bm == 0.0 and len(cur_p) >= 2:
                _flush_seg(cur_p, cur_b)
                cur_p = [pm]
                cur_b = [0.0]
        if len(cur_p) >= 2:
            _flush_seg(cur_p, cur_b)

    return (
        np.asarray(lvl_p_list, dtype=np.float64),
        np.asarray(lvl_b_list, dtype=np.float64),
        np.asarray(lvl_tp_list, dtype=np.float64),
        np.asarray(lvl_tvp_list, dtype=np.float64),
        np.asarray(lvl_tve_list, dtype=np.float64),
        cands,
        regions,
    )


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

    lvl_p, lvl_b, lvl_tp, lvl_tvp, lvl_tve, cands, regions = (
        _parcel_level_buoyancies_and_candidates(
            t_parcel, r_parcel, p_parcel, env, pseudo_adiabatic, thermo
        )
    )
    if len(lvl_p) < 2:
        return None

    n_sub = max(1, int(substeps))
    p_nodes: list[float] = [float(lvl_p[0])]
    b_lin_nodes: list[float] = [float(lvl_b[0])]
    tve_nodes: list[float] = [float(lvl_tve[0])]

    for m in range(1, len(lvl_p)):
        p_lo, p_hi = float(lvl_p[m - 1]), float(lvl_p[m])
        lp_lo, lp_hi = math.log(p_lo), math.log(p_hi)
        b_lo, b_hi = float(lvl_b[m - 1]), float(lvl_b[m])
        tve_lo, tve_hi = float(lvl_tve[m - 1]), float(lvl_tve[m])

        fracs = [s / n_sub for s in range(1, n_sub)]
        if (b_lo > 0.0 and b_hi < 0.0) or (b_lo < 0.0 and b_hi > 0.0):
            f_zero = b_lo / (b_lo - b_hi)
            if all(abs(f_zero - fr) > 1e-12 for fr in fracs):
                fracs.append(f_zero)
                fracs.sort()
        fracs.append(1.0)

        for fr in fracs:
            if fr == 1.0:
                p_nodes.append(p_hi)
                b_lin_nodes.append(b_hi)
                tve_nodes.append(tve_hi)
            else:
                lp_cur = lp_lo + fr * (lp_hi - lp_lo)
                p_nodes.append(math.exp(lp_cur))
                b_cur = 0.0 if abs(b_lo + fr * (b_hi - b_lo)) < 1e-15 else b_lo + fr * (b_hi - b_lo)
                b_lin_nodes.append(b_cur)
                tve_nodes.append(tve_lo + fr * (tve_hi - tve_lo))

    p_grid = np.asarray(p_nodes, dtype=np.float64)
    buoy_grid = np.asarray(b_lin_nodes, dtype=np.float64)
    tv_env_grid = np.asarray(tve_nodes, dtype=np.float64)
    t_par_grid = np.empty_like(p_grid)
    tv_par_grid = np.empty_like(p_grid)
    work_grid = np.zeros_like(p_grid)

    log_pp = math.log(p_parcel)
    s_parcel = total_entropy(t_parcel, r_parcel, p_parcel, thermo)
    kappa_dry = thermo.rd / thermo.cpd
    kappa_moist = (thermo.rd + r_parcel * thermo.rv) / (thermo.cpd + r_parcel * thermo.cpv)
    t_prev, r_prev, lp_prev = t_parcel, r_parcel, log_pp

    for k in range(len(p_grid)):
        pk = float(p_grid[k])
        lpk = math.log(pk)
        tg, rg, ok = step_parcel_level(
            pk,
            lpk,
            t_parcel,
            r_parcel,
            p_parcel,
            log_pp,
            s_parcel,
            kappa_dry,
            kappa_moist,
            t_prev,
            r_prev,
            lp_prev,
            thermo,
        )
        if not ok:
            tg, rg = t_prev, r_prev
        t_prev, r_prev, lp_prev = tg, rg, lpk
        r_tot = rg if pseudo_adiabatic else r_parcel
        t_par_grid[k] = tg
        tv_par_grid[k] = density_temperature(tg, r_tot, rg, thermo)
        if k > 0:
            dln = math.log(float(p_grid[k - 1])) - lpk
            work_grid[k], _, _ = integrate_layer_buoyancy(
                float(work_grid[k - 1]),
                float(buoy_grid[k - 1]),
                float(buoy_grid[k]),
                dln,
                thermo.rd,
            )

    p_lcl = _entropy_conserving_lcl_pa(t_parcel, r_parcel, p_parcel, thermo)
    return ParcelProfileCurves(
        p_pa=p_grid,
        t_parcel_k=t_par_grid,
        tv_parcel_k=tv_par_grid,
        tv_env_k=tv_env_grid,
        buoyancy_k=buoy_grid,
        work_j_kg=work_grid,
        level_p_pa=lvl_p,
        level_buoyancy_k=lvl_b,
        candidates=tuple(cands),
        regions=tuple(regions),
        p_launch_pa=p_parcel,
        p_lcl_pa=p_lcl,
        p_lfc_pa=float(ascent.p_lfc),
        p_outflow_pa=float(ascent.p_outflow),
        t_outflow_k=float(ascent.t_outflow),
        cape_j_kg=float(ascent.cape),
    )


def _build_candidate_branches(
    p_seq: np.ndarray,
    sst: float,
    es_sst: float,
    ev_surf: float,
    env: Environment,
    cape_amb: float,
    msl: float,
    cb_seq: np.ndarray,
    cs_seq: np.ndarray,
    options: PotentialIntensityOptions,
    thermo: ThermoConstants,
) -> tuple[CandidateBranchCurve, ...]:
    """Track candidate LNBs across ``p_seq`` and build continuous ``W_c(p)`` and ``F_c(p)``."""
    n_pts = len(p_seq)
    tracks: list[dict[str, Any]] = []

    for k in range(n_pts):
        pk = float(p_seq[k])
        p_launch = min(pk, float(env.p[0]))
        if p_launch <= max(es_sst, ev_surf):
            continue
        r_sat = calc_mixing_ratio(es_sst, p_launch, thermo)
        tv_sst = density_temperature(sst, r_sat, r_sat, thermo)
        tv_surf = 0.5 * (float(env.Tv[0]) + tv_sst)

        *_, cands, _ = _parcel_level_buoyancies_and_candidates(
            sst, r_sat, p_launch, env, options.pseudo_adiabatic, thermo
        )
        if not cands:
            continue

        used_tracks: set[int] = set()
        for c in cands:
            best_t = -1
            best_dist = 0.20
            for t_i, trk in enumerate(tracks):
                if t_i in used_tracks or trk["last_k"] < k - 2:
                    continue
                dist = abs(math.log(c.p_lnb_pa / trk["last_p_lnb"]))
                if dist < best_dist:
                    best_dist = dist
                    best_t = t_i
            if best_t == -1:
                best_t = len(tracks)
                tracks.append(
                    {
                        "w": np.full(n_pts, np.nan),
                        "f": np.full(n_pts, np.nan),
                        "po": np.full(n_pts, np.nan),
                        "to_vals": [],
                        "sel": np.zeros(n_pts, dtype=bool),
                        "last_k": -99,
                        "last_p_lnb": c.p_lnb_pa,
                    }
                )
            used_tracks.add(best_t)
            trk = tracks[best_t]
            trk["last_k"] = k
            trk["last_p_lnb"] = c.p_lnb_pa
            trk["w"][k] = c.work_j_kg
            trk["po"][k] = c.p_lnb_pa
            trk["to_vals"].append(c.t_outflow_k)
            trk["sel"][k] = c.is_selected

            # Candidate-branch residual F_c(p) = G_c(p) - p using BE02 pressure_drop() with
            # CAPE*(p) = max_j W_j(p) and candidate outflow temperature T_{O,c}(p):
            rat_c = (sst / c.t_outflow_k) if options.dissipative_heating else 1.0
            cape_s = float(cs_seq[k]) if math.isfinite(cs_seq[k]) else max(0.0, c.work_j_kg)
            cape_b = float(cb_seq[k]) if math.isfinite(cb_seq[k]) else 0.0
            st_c = RmwState(
                cape_boundary=cape_b,
                cape_saturated=cape_s,
                rat=rat_c,
                tv_surface=tv_surf,
                t_outflow=c.t_outflow_k,
                p_outflow=c.p_lnb_pa,
                p_lfc=math.nan,
                p_next_plume=math.nan,
                j_outflow=0,
                outflow_status=PARCEL_TOP_TRUNCATED if c.is_top_truncated else PARCEL_OK,
                j_outflow_m=0,
                outflow_status_m=PARCEL_OK,
                failure_status=0,
                ok=True,
            )
            g_c = pressure_drop(st_c, cape_amb, msl, options.ck_cd, thermo.rd, 0.5)
            trk["f"][k] = g_c - pk

    valid_tracks = [t for t in tracks if int(np.sum(np.isfinite(t["w"]))) >= 2]
    if not valid_tracks:
        return ()

    for trk in valid_tracks:
        trk["med_po"] = float(np.nanmedian(trk["po"]))
    valid_tracks.sort(key=lambda t: t["med_po"], reverse=True)

    out_branches: list[CandidateBranchCurve] = []
    for idx_t, trk in enumerate(valid_tracks):
        if len(valid_tracks) == 1:
            role = "single"
        elif idx_t == 0:
            role = "shallow"
        elif idx_t == len(valid_tracks) - 1:
            role = "deep"
        else:
            role = "mid"

        out_branches.append(
            CandidateBranchCurve(
                p_rmw_pa=p_seq.copy(),
                work_j_kg=trk["w"],
                f_pa=trk["f"],
                p_outflow_pa=trk["po"],
                t_outflow_k=float(np.mean(trk["to_vals"])),
                selected_mask=trk["sel"],
                role=role,
            )
        )
    return tuple(out_branches)


_DEFAULT_OPTIONS = PotentialIntensityOptions()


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
    cape_amb = float(asc_amb.cape)

    kopts = options._to_kernel_options()
    p_floor_phys = float(compute_p_floor(es_sst, ev_surf, env, kopts.p_rmw_min, thermo))
    if p_floor_phys >= msl:
        return None

    if p_min_scan_pa is None:
        res_u = potential_intensity(
            sst=sst,
            msl=msl,
            p=env.p,
            t=env.T,
            mixing_ratio=env.R,
            options=replace(options, equilibrium="upper"),
            thermo=thermo,
            diagnostics=True,
        )
        res_l = potential_intensity(
            sst=sst,
            msl=msl,
            p=env.p,
            t=env.T,
            mixing_ratio=env.R,
            options=replace(options, equilibrium="lower"),
            thermo=thermo,
            diagnostics=True,
        )
        if int(res_u.status) == int(PotentialIntensityStatus.HYPERCANE_NO_EQUILIBRIUM):
            p_min_scan_pa = max(p_floor_phys, 0.45 * msl)
        elif res_l.ok and res_l.diagnostics is not None:
            drop = max(msl - float(res_l.diagnostics.p_rmw), 150.0)
            span = min(max(1.85 * drop, 320.0), msl - p_floor_phys)
            p_min_scan_pa = msl - span
        else:
            p_min_scan_pa = max(p_floor_phys, msl - 2500.0)

    p_lo = max(p_floor_phys, float(p_min_scan_pa))
    p_grid = np.linspace(msl, p_lo, n_points)

    f_arr = np.full(n_points, np.nan)
    g_arr = np.full(n_points, np.nan)
    po_arr = np.full(n_points, np.nan)
    to_arr = np.full(n_points, np.nan)
    cs_arr = np.full(n_points, np.nan)
    cb_arr = np.full(n_points, np.nan)

    for k in range(n_points):
        fv, st = _eval_pressure_residual(
            float(p_grid[k]), sst, es_sst, ev_surf, env, cape_amb, msl, kopts, thermo
        )
        if st.ok:
            f_arr[k] = fv
            g_arr[k] = pressure_drop(st, cape_amb, msl, kopts.ck_cd, thermo.rd, 0.5)
            po_arr[k] = st.p_outflow
            to_arr[k] = st.t_outflow
            cs_arr[k] = st.cape_saturated
            cb_arr[k] = st.cape_boundary

    jump_locs: list[int] = []
    p_list = p_grid.tolist()
    f_list = f_arr.tolist()
    g_list = g_arr.tolist()
    po_list = po_arr.tolist()
    to_list = to_arr.tolist()
    cs_list = cs_arr.tolist()
    cb_list = cb_arr.tolist()

    offset = 0
    for k in range(1, n_points):
        po_prev, po_cur = po_arr[k - 1], po_arr[k]
        both_fin = math.isfinite(po_prev) and math.isfinite(po_cur)
        is_jump = (
            abs(math.log(po_cur / po_prev)) > 0.015
            if both_fin
            else (math.isfinite(po_prev) != math.isfinite(po_cur))
        )
        if is_jump and math.isfinite(f_arr[k - 1]) and math.isfinite(f_arr[k]):
            a_j, b_j = float(p_grid[k]), float(p_grid[k - 1])
            for _ in range(38):
                m_j = 0.5 * (a_j + b_j)
                _, stm = _eval_pressure_residual(
                    m_j, sst, es_sst, ev_surf, env, cape_amb, msl, kopts, thermo
                )
                same_hi = (
                    abs(stm.p_outflow - po_prev) < 0.25 * abs(po_cur - po_prev)
                    if (both_fin and math.isfinite(stm.p_outflow))
                    else (math.isfinite(stm.p_outflow) == math.isfinite(po_prev))
                )
                if same_hi:
                    b_j = m_j
                else:
                    a_j = m_j
            fa_j, sta_j = _eval_pressure_residual(
                a_j, sst, es_sst, ev_surf, env, cape_amb, msl, kopts, thermo
            )
            fb_j, stb_j = _eval_pressure_residual(
                b_j, sst, es_sst, ev_surf, env, cape_amb, msl, kopts, thermo
            )
            if abs(fb_j - fa_j) > 1.0:
                ins = k + offset
                p_list[ins:ins] = [b_j, a_j]
                f_list[ins:ins] = [fb_j, fa_j]
                g_list[ins:ins] = [fb_j + b_j, fa_j + a_j]
                po_list[ins:ins] = [stb_j.p_outflow, sta_j.p_outflow]
                to_list[ins:ins] = [stb_j.t_outflow, sta_j.t_outflow]
                cs_list[ins:ins] = [stb_j.cape_saturated, sta_j.cape_saturated]
                cb_list[ins:ins] = [stb_j.cape_boundary, sta_j.cape_boundary]
                jump_locs.append(ins + 1)
                offset += 2

    p_final = np.asarray(p_list, dtype=np.float64)
    cs_final = np.asarray(cs_list, dtype=np.float64)
    cb_final = np.asarray(cb_list, dtype=np.float64)
    branches = _build_candidate_branches(
        p_final, sst, es_sst, ev_surf, env, cape_amb, msl, cb_final, cs_final, options, thermo
    )

    return FixedPointScanCurves(
        p_rmw_pa=p_final,
        f_pa=np.asarray(f_list, dtype=np.float64),
        g_pa=np.asarray(g_list, dtype=np.float64),
        p_outflow_pa=np.asarray(po_list, dtype=np.float64),
        t_outflow_k=np.asarray(to_list, dtype=np.float64),
        cape_star_j_kg=cs_final,
        cape_boundary_j_kg=cb_final,
        jump_indices=np.asarray(jump_locs, dtype=np.int64),
        branches=branches,
    )


def _status_badge_color(status: PotentialIntensityStatus) -> str:
    code = int(status)
    if code == 0:
        return FIG_POS_INK
    if code in (1, 2):
        return FIG_TEAL
    if code in (3, 4, 5):
        return FIG_BLUE
    if code in (10, 11):
        return FIG_GRAY
    return FIG_NEG_INK


def _style_pgf_axis(ax: Any, hide_x_labels: bool = False) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(FIG_GRAY)
    ax.spines["bottom"].set_color(FIG_GRAY)
    ax.spines["left"].set_linewidth(0.6)
    ax.spines["bottom"].set_linewidth(0.6)
    ax.tick_params(
        axis="both", colors=FIG_GRAY, labelsize=8.2, direction="out", length=3.0, width=0.6
    )
    if hide_x_labels:
        ax.tick_params(labelbottom=False)


def _branch_colors(role: str) -> tuple[str, float]:
    if role == "deep":
        return FIG_ORANGE, 0.45
    if role == "mid":
        return FIG_GRAY, 0.45
    return FIG_BLUE, 0.42


def _draw_skewt_panel(
    ax_prof: Any,
    *,
    p_hpa_plot: np.ndarray,
    t_plot: np.ndarray,
    td_plot: np.ndarray,
    sst_f: float,
    msl_f: float,
    nan_t_lvls: np.ndarray,
    nan_h_lvls: np.ndarray,
    neg_h_lvls: np.ndarray,
    prof_primary: ParcelProfileCurves | None,
    prof_secondary: ParcelProfileCurves | None,
    opts: PotentialIntensityOptions,
    y_bot_hpa: float,
    y_top_hpa: float,
) -> None:
    """Render Column 1: Skew-T / log-p environmental sounding and parcel density-temperature."""
    p_iso = np.geomspace(y_bot_hpa, y_top_hpa, 80)
    for tc_iso in range(-90, 95, 10):
        ax_prof.plot(
            _skew_x(float(tc_iso), p_iso),
            p_iso,
            color="#EBEBEB" if (tc_iso % 20 != 0) else FIG_GRID,
            lw=0.45 if (tc_iso % 20 != 0) else 0.65,
            zorder=0,
        )

    fin_t = np.isfinite(t_plot)
    fin_td = np.isfinite(td_plot)
    if np.any(fin_t):
        ax_prof.plot(
            _skew_x(t_plot[fin_t] - 273.15, p_hpa_plot[fin_t]),
            p_hpa_plot[fin_t],
            "-o",
            color=FIG_INK,
            lw=1.4,
            ms=3.4,
            mec="#ffffff",
            mew=0.45,
            label="Env T",
            zorder=4,
        )
    if np.any(fin_td):
        ax_prof.plot(
            _skew_x(td_plot[fin_td] - 273.15, p_hpa_plot[fin_td]),
            p_hpa_plot[fin_td],
            "-",
            color=FIG_TEAL,
            lw=1.3,
            label="Env Td",
            zorder=3,
        )

    if math.isfinite(sst_f) and sst_f > 150.0:
        p_sst_m = (
            (msl_f / 100.0)
            if math.isfinite(msl_f)
            else (p_hpa_plot[0] if len(p_hpa_plot) else 1000.0)
        )
        ax_prof.plot(
            [_skew_x(sst_f - 273.15, p_sst_m)],
            [p_sst_m],
            "o",
            ms=6.5,
            color=FIG_ORANGE,
            mec="#ffffff",
            mew=1.0,
            label=f"SST ({sst_f - 273.15:.1f} °C)",
            zorder=7,
        )

    for lv_arr, col, lbl in [
        (nan_t_lvls, FIG_RED, "Missing T (NaN)"),
        (nan_h_lvls, FIG_ORANGE, "Missing q/r (NaN)"),
        (neg_h_lvls, "#7C3AED", "Unphysical q/r < 0"),
    ]:
        for idx_lv, plv in enumerate(lv_arr):
            ax_prof.axhline(
                plv, color=col, ls=":", lw=1.3, label=lbl if idx_lv == 0 else None, zorder=6
            )

    if prof_primary is not None:
        pp_hpa = prof_primary.p_pa / 100.0
        x_env_tv = _skew_x(prof_primary.tv_env_k - 273.15, pp_hpa)
        x_par_tv = _skew_x(prof_primary.tv_parcel_k - 273.15, pp_hpa)
        ax_prof.plot(x_env_tv, pp_hpa, "--", color=FIG_GRAY, lw=0.9, label="Env Tv", zorder=3)

        p_top_shade = (
            min(c.p_lnb_pa for c in prof_primary.candidates) / 100.0
            if prof_primary.candidates
            else 0.0
        )
        shade_mask = pp_hpa >= p_top_shade - 1e-6
        if np.any(shade_mask):
            ax_prof.fill_betweenx(
                pp_hpa[shade_mask],
                x_env_tv[shade_mask],
                x_par_tv[shade_mask],
                where=(x_par_tv[shade_mask] >= x_env_tv[shade_mask]),
                color=FIG_GREEN,
                alpha=0.28,
                interpolate=True,
                lw=0,
            )
            ax_prof.fill_betweenx(
                pp_hpa[shade_mask],
                x_env_tv[shade_mask],
                x_par_tv[shade_mask],
                where=(x_par_tv[shade_mask] < x_env_tv[shade_mask]),
                color=FIG_RED,
                alpha=0.28,
                interpolate=True,
                lw=0,
            )

        lbl_p = "Parcel T_rho*" if prof_secondary is None else f"Parcel T_rho ({opts.equilibrium})"
        ax_prof.plot(x_par_tv, pp_hpa, "-", color=FIG_BLUE, lw=1.6, label=lbl_p, zorder=5)

    if prof_secondary is not None:
        alt_lbl = "lower" if opts.equilibrium == "upper" else "upper"
        pp_alt = prof_secondary.p_pa / 100.0
        ax_prof.plot(
            _skew_x(prof_secondary.tv_parcel_k - 273.15, pp_alt),
            pp_alt,
            "--",
            color=FIG_ORANGE,
            lw=1.4,
            label=f"Parcel T_rho ({alt_lbl})",
            zorder=5,
        )

    x_vals_s: list[np.ndarray] = []
    trop_t = fin_t & (p_hpa_plot >= max(70.0, y_top_hpa))
    if np.any(trop_t):
        x_vals_s.append(_skew_x(t_plot[trop_t] - 273.15, p_hpa_plot[trop_t]))
    trop_td = fin_td & (p_hpa_plot >= 250.0) & (td_plot >= 200.0)
    if np.any(trop_td):
        x_vals_s.append(_skew_x(td_plot[trop_td] - 273.15, p_hpa_plot[trop_td]))
    if prof_primary is not None:
        p_m = prof_primary.p_pa / 100.0 >= max(70.0, y_top_hpa)
        if np.any(p_m):
            x_vals_s.append(
                _skew_x(prof_primary.tv_parcel_k[p_m] - 273.15, (prof_primary.p_pa / 100.0)[p_m])
            )
    if prof_secondary is not None:
        p_m2 = prof_secondary.p_pa / 100.0 >= max(70.0, y_top_hpa)
        if np.any(p_m2):
            x_vals_s.append(
                _skew_x(
                    prof_secondary.tv_parcel_k[p_m2] - 273.15, (prof_secondary.p_pa / 100.0)[p_m2]
                )
            )
    if x_vals_s:
        all_xs = np.concatenate(x_vals_s)
        ax_prof.set_xlim(float(np.min(all_xs)) - 6.0, float(np.max(all_xs)) + 6.0)
    else:
        ax_prof.set_xlim(-35.0, 42.0)

    ax_prof.set_ylabel("pressure (hPa)", fontsize=9.0, fontweight="bold")
    ax_prof.set_xlabel("Skewed Temperature (°C at 1000 hPa, skewed isotherms)", fontsize=8.8)
    ax_prof.set_title("1. Sounding (Skew-T / log-p)", loc="left", fontsize=9.8, fontweight="bold")
    ax_prof.legend(
        loc="lower left", fontsize=7.2, frameon=True, facecolor="#ffffff", edgecolor=FIG_GRID
    )


def _draw_buoyancy_panel(
    ax_buoy: Any,
    *,
    prof_primary: ParcelProfileCurves | None,
    prof_secondary: ParcelProfileCurves | None,
    opts: PotentialIntensityOptions,
    st_enum: PotentialIntensityStatus,
    y_top_hpa: float,
) -> None:
    """Render Column 2: Parcel buoyancy ``b(p)`` (K) with signed region work fills & LNB markers."""
    ax_buoy.axvline(0.0, color=FIG_GRAY, lw=0.75, zorder=1)
    if prof_primary is not None:
        pp_hpa = prof_primary.p_pa / 100.0
        b_arr = prof_primary.buoyancy_k

        for reg in prof_primary.regions:
            r_hpa = reg.p_pa / 100.0
            ax_buoy.fill_betweenx(
                r_hpa,
                0.0,
                reg.buoyancy_k,
                color=FIG_GREEN if reg.is_positive else FIG_RED,
                alpha=0.32,
                lw=0,
                zorder=2,
            )
            if abs(reg.work_j_kg) >= 8.0:
                b_peak = float(
                    np.max(reg.buoyancy_k) if reg.is_positive else np.min(reg.buoyancy_k)
                )
                x_lbl = 0.42 * b_peak if reg.is_positive else max(0.35 * b_peak, b_peak + 0.35)
                if not reg.is_positive and abs(b_peak) < 1.2:
                    x_lbl = 0.55
                sign_str = "+" if reg.work_j_kg >= 0.0 else ""
                ax_buoy.text(
                    x_lbl,
                    reg.p_mid_pa / 100.0,
                    f"{sign_str}{reg.work_j_kg:.0f}",
                    fontsize=7.8,
                    fontweight="bold",
                    color=FIG_POS_INK if reg.is_positive else FIG_NEG_INK,
                    ha="center" if reg.is_positive else "left",
                    va="center",
                    bbox={
                        "boxstyle": "round,pad=0.14",
                        "facecolor": "#ffffff",
                        "alpha": 0.72,
                        "edgecolor": "none",
                    },
                    zorder=6,
                )

        ax_buoy.plot(
            prof_primary.level_buoyancy_k,
            prof_primary.level_p_pa / 100.0,
            "-o",
            color=FIG_INK,
            lw=1.35,
            ms=3.3,
            mec="#ffffff",
            mew=0.45,
            label="b(p) at levels" if prof_secondary is None else f"b(p) ({opts.equilibrium})",
            zorder=4,
        )

        if prof_secondary is not None:
            alt_lbl = "lower" if opts.equilibrium == "upper" else "upper"
            ax_buoy.plot(
                prof_secondary.level_buoyancy_k,
                prof_secondary.level_p_pa / 100.0,
                "--",
                color=FIG_ORANGE,
                lw=1.25,
                label=f"b(p) ({alt_lbl})",
                zorder=4,
            )

        n_cands = len(prof_primary.candidates)
        placed_lnb_hpa: list[float] = []
        for c_i, cand in enumerate(prof_primary.candidates):
            c_col = (
                FIG_BLUE
                if (n_cands == 1 or c_i == 0)
                else (FIG_ORANGE if c_i == n_cands - 1 else FIG_GRAY)
            )
            p_c_hpa = cand.p_lnb_pa / 100.0
            ax_buoy.plot(
                [0.0],
                [p_c_hpa],
                "o",
                ms=6.0,
                mfc=c_col if cand.is_selected else "#ffffff",
                mec="#ffffff" if cand.is_selected else c_col,
                mew=0.9 if cand.is_selected else 1.5,
                zorder=7,
            )
            crowded = any(abs(math.log(p_c_hpa / prev_p)) < 0.10 for prev_p in placed_lnb_hpa)
            placed_lnb_hpa.append(p_c_hpa)
            if crowded and not cand.is_selected:
                xy_off = (-5, 0)
                ha_lbl = "right"
                va_lbl = "center"
            else:
                xy_off = (5, 2 if cand.is_selected else -2)
                ha_lbl = "left"
                va_lbl = "bottom" if cand.is_selected else "top"
            ax_buoy.annotate(
                f"Wc={cand.work_j_kg:.0f}",
                xy=(0.0, p_c_hpa),
                xytext=xy_off,
                textcoords="offset points",
                fontsize=7.3,
                fontweight="bold" if cand.is_selected else "normal",
                color=FIG_INK if cand.is_selected else FIG_GRAY,
                va=va_lbl,
                ha=ha_lbl,
                zorder=8,
            )

        p_cut = min(120.0, max(y_top_hpa, 1.0))
        if prof_primary.candidates:
            p_cut = min(p_cut, min(c.p_lnb_pa for c in prof_primary.candidates) / 100.0 * 0.85)
        t_mask = pp_hpa >= p_cut
        b_sub = b_arr[t_mask] if np.any(t_mask) else b_arr
        b_lo = min(-2.5, float(np.min(b_sub)) - 1.2)
        b_hi = max(3.5, float(np.max(b_sub)) + 2.2)
        if prof_secondary is not None:
            t_mask2 = (prof_secondary.p_pa / 100.0) >= p_cut
            b_sub2 = (
                prof_secondary.buoyancy_k[t_mask2] if np.any(t_mask2) else prof_secondary.buoyancy_k
            )
            b_lo = min(b_lo, float(np.min(b_sub2)) - 1.2)
            b_hi = max(b_hi, float(np.max(b_sub2)) + 2.2)
        ax_buoy.set_xlim(max(-16.0, b_lo), b_hi)
    else:
        ax_buoy.text(
            0.5,
            0.5,
            f"Parcel ascent unavailable\n({st_enum.name})",
            transform=ax_buoy.transAxes,
            ha="center",
            va="center",
            fontsize=9.0,
            color=FIG_GRAY,
        )

    ax_buoy.set_xlabel("buoyancy b(p) (K)", fontsize=8.8)
    ax_buoy.set_title(
        "2. Parcel Buoyancy & Region Work", loc="left", fontsize=9.8, fontweight="bold"
    )
    if ax_buoy.get_legend_handles_labels()[0]:
        ax_buoy.legend(
            loc="lower right", fontsize=7.2, frameon=True, facecolor="#ffffff", edgecolor=FIG_GRID
        )


def _draw_work_panel(
    ax_work: Any,
    *,
    prof_primary: ParcelProfileCurves | None,
    prof_secondary: ParcelProfileCurves | None,
    res_main: PotentialIntensityResult,
    env: Environment,
    msl_f: float,
    opts: PotentialIntensityOptions,
    thermo: ThermoConstants,
    st_enum: PotentialIntensityStatus,
    y_top_hpa: float,
) -> None:
    """Render Column 3: Cumulative buoyancy work ``W(p)`` (J/kg) matching ``CAPE*``."""
    ax_work.axvline(0.0, color=FIG_GRAY, lw=0.75, zorder=1)
    if prof_primary is not None:
        pp_hpa = prof_primary.p_pa / 100.0
        lbl_w = "W*(p)" if prof_secondary is None else f"W*(p) ({opts.equilibrium})"
        ax_work.plot(
            prof_primary.work_j_kg, pp_hpa, "-", color=FIG_BLUE, lw=1.9, label=lbl_w, zorder=4
        )

        max_w_seen = max(50.0, float(np.max(prof_primary.work_j_kg)), prof_primary.cape_j_kg)

        n_cands = len(prof_primary.candidates)
        for c_i, cand in enumerate(prof_primary.candidates):
            c_col = (
                FIG_BLUE
                if (n_cands == 1 or c_i == 0)
                else (FIG_ORANGE if c_i == n_cands - 1 else FIG_GRAY)
            )
            ax_work.plot(
                [cand.work_j_kg],
                [cand.p_lnb_pa / 100.0],
                "o",
                ms=6.0,
                mfc=c_col if cand.is_selected else "#ffffff",
                mec="#ffffff" if cand.is_selected else c_col,
                mew=0.9 if cand.is_selected else 1.4,
                zorder=7,
                label=f"CAPE* = {cand.work_j_kg:.0f}" if cand.is_selected else None,
            )

        if res_main.diagnostics is not None and res_main.diagnostics.cape_boundary > 0.0:
            ev_s = vapor_pressure(float(env.R[0]), msl_f, thermo)
            p_l_b = min(
                float(res_main.diagnostics.p_rmw)
                if math.isfinite(res_main.diagnostics.p_rmw)
                else msl_f,
                float(env.p[0]),
            )
            if ev_s < p_l_b:
                r_b = calc_mixing_ratio(ev_s, p_l_b, thermo)
                prof_bnd = trace_parcel_profile(
                    t_parcel=float(env.T[0]),
                    r_parcel=r_b,
                    p_parcel=p_l_b,
                    env=env,
                    pseudo_adiabatic=opts.pseudo_adiabatic,
                    thermo=thermo,
                )
                if prof_bnd is not None:
                    ax_work.plot(
                        prof_bnd.work_j_kg,
                        prof_bnd.p_pa / 100.0,
                        ":",
                        color=FIG_TEAL,
                        lw=1.6,
                        label=f"W_b (CAPE_b={prof_bnd.cape_j_kg:.0f})",
                        zorder=3,
                    )
                    max_w_seen = max(max_w_seen, prof_bnd.cape_j_kg)

        if prof_secondary is not None:
            alt_lbl = "lower" if opts.equilibrium == "upper" else "upper"
            alt_col = FIG_ORANGE if opts.equilibrium == "upper" else FIG_BLUE
            ax_work.plot(
                prof_secondary.work_j_kg,
                prof_secondary.p_pa / 100.0,
                "--",
                color=alt_col,
                lw=1.5,
                label=f"W*(p) ({alt_lbl})",
                zorder=5,
            )
            for cand in prof_secondary.candidates:
                if cand.is_selected:
                    ax_work.plot(
                        [cand.work_j_kg],
                        [cand.p_lnb_pa / 100.0],
                        "o",
                        ms=6.0,
                        mfc=alt_col,
                        mec="#ffffff",
                        mew=0.9,
                        zorder=7,
                        label=f"CAPE* ({alt_lbl}) = {cand.work_j_kg:.0f}",
                    )
            max_w_seen = max(max_w_seen, prof_secondary.cape_j_kg)

        p_cut_w = min(120.0, max(y_top_hpa, 1.0))
        if prof_primary.candidates:
            p_cut_w = min(p_cut_w, min(c.p_lnb_pa for c in prof_primary.candidates) / 100.0 * 0.88)
        t_mask_w = pp_hpa >= p_cut_w
        w_lo_trop = float(np.min(prof_primary.work_j_kg[t_mask_w])) if np.any(t_mask_w) else -50.0
        w_hi = max(80.0, max_w_seen * 1.18)
        ax_work.set_xlim(max(-0.55 * w_hi, min(-20.0, w_lo_trop * 1.15)), w_hi)
    else:
        ax_work.text(
            0.5,
            0.5,
            f"Work unavailable\n({st_enum.name})",
            transform=ax_work.transAxes,
            ha="center",
            va="center",
            fontsize=9.0,
            color=FIG_GRAY,
        )

    ax_work.set_xlabel("running work W(p) (J/kg)", fontsize=8.8)
    ax_work.set_title("3. Cumulative Buoyancy Work", loc="left", fontsize=9.8, fontweight="bold")
    if ax_work.get_legend_handles_labels()[0]:
        ax_work.legend(
            loc="lower right", fontsize=7.2, frameon=True, facecolor="#ffffff", edgecolor=FIG_GRID
        )


def _draw_branches_panel(
    ax_wc: Any,
    ax_fp: Any,
    *,
    fp_curves: FixedPointScanCurves | None,
    res_main: PotentialIntensityResult,
    res_alt: PotentialIntensityResult | None,
    opts: PotentialIntensityOptions,
    st_enum: PotentialIntensityStatus,
    badge_col: str,
) -> None:
    """Render Column 4: Stacked candidate work ``W_c(p)`` and residual ``F_c(p)`` panels."""
    _style_pgf_axis(ax_wc, hide_x_labels=True)
    _style_pgf_axis(ax_fp, hide_x_labels=False)

    if fp_curves is None or not np.any(np.isfinite(fp_curves.f_pa)):
        ax_wc.set_xticks([])
        ax_wc.set_yticks([])
        ax_wc.set_title(
            "4. Candidate Branches & Fixed-Point Residual",
            loc="left",
            fontsize=9.8,
            fontweight="bold",
        )
        ax_fp.text(
            0.5,
            0.65,
            f"Fixed-point scan skipped\nPotentialIntensityStatus.{st_enum.name}",
            transform=ax_fp.transAxes,
            ha="center",
            va="center",
            fontsize=9.8,
            fontweight="bold",
            color=badge_col,
            bbox={"boxstyle": "round,pad=0.5", "facecolor": "#f8fafc", "edgecolor": badge_col},
        )
        ax_fp.set_xlabel("candidate eyewall pressure p_rmw (hPa)", fontsize=8.8)
        return

    p_rmw_hpa = fp_curves.p_rmw_pa / 100.0
    max_abs_f = float(np.nanmax(np.abs(fp_curves.f_pa)))
    use_pa_units = max_abs_f < 250.0
    f_scale = 1.0 if use_pa_units else 0.01
    f_unit = "Pa" if use_pa_units else "hPa"

    ax_wc.axhline(0.0, color=FIG_GRAY, lw=0.55, zorder=1)
    ax_fp.axhline(0.0, color=FIG_GRAY, lw=0.75, zorder=1)
    ax_wc.grid(axis="y", color=FIG_GRID, lw=0.5)
    ax_fp.grid(axis="y", color=FIG_GRID, lw=0.5)

    for j_i, j_idx in enumerate(fp_curves.jump_indices):
        p_tie_hpa = 0.5 * (float(p_rmw_hpa[j_idx - 1]) + float(p_rmw_hpa[j_idx]))
        ax_wc.axvline(p_tie_hpa, color=FIG_GRID, lw=0.8, zorder=1)
        ax_fp.axvline(p_tie_hpa, color=FIG_GRID, lw=0.8, zorder=1)
        if j_i == 0:
            ax_wc.text(
                p_tie_hpa,
                0.96,
                " tie",
                transform=ax_wc.get_xaxis_transform(),
                fontsize=7.8,
                color=FIG_INK,
                va="top",
                ha="left",
            )

    if fp_curves.branches:
        for br in fp_curves.branches:
            col, alpha_unsel = _branch_colors(br.role)
            bp_hpa = br.p_rmw_pa / 100.0
            fin_b = np.isfinite(br.work_j_kg)
            ax_wc.plot(
                bp_hpa[fin_b], br.work_j_kg[fin_b], color=col, lw=0.9, alpha=alpha_unsel, zorder=2
            )
            ax_fp.plot(
                bp_hpa[fin_b],
                br.f_pa[fin_b] * f_scale,
                color=col,
                lw=0.9,
                alpha=alpha_unsel,
                zorder=2,
            )

            sel = br.selected_mask & fin_b
            if np.any(sel):
                lbl_br = (
                    f"shallow ({br.t_outflow_k:.0f} K)"
                    if br.role == "shallow"
                    else (
                        f"deep ({br.t_outflow_k:.0f} K)"
                        if br.role == "deep"
                        else f"selected ({br.t_outflow_k:.0f} K)"
                    )
                )
                idx_s = np.flatnonzero(sel)
                splits_s = np.where(np.diff(idx_s) > 1)[0] + 1
                for r_i, run in enumerate(np.split(idx_s, splits_s)):
                    ax_wc.plot(bp_hpa[run], br.work_j_kg[run], color=col, lw=2.0, zorder=4)
                    ax_fp.plot(
                        bp_hpa[run],
                        br.f_pa[run] * f_scale,
                        color=col,
                        lw=2.0,
                        label=lbl_br if r_i == 0 else None,
                        zorder=4,
                    )

        if np.any(fp_curves.cape_boundary_j_kg > 1.0):
            ax_wc.plot(
                p_rmw_hpa,
                fp_curves.cape_boundary_j_kg,
                ":",
                color=FIG_TEAL,
                lw=1.3,
                label="CAPE_b",
                zorder=3,
            )
    else:
        ax_fp.plot(
            p_rmw_hpa,
            fp_curves.f_pa * f_scale,
            color=FIG_BLUE,
            lw=2.0,
            label="F(p_rmw)",
            zorder=4,
        )

    for j_idx in fp_curves.jump_indices:
        ax_fp.plot(
            [p_rmw_hpa[j_idx - 1], p_rmw_hpa[j_idx]],
            [fp_curves.f_pa[j_idx - 1] * f_scale, fp_curves.f_pa[j_idx] * f_scale],
            "-",
            color=FIG_GRAY,
            lw=0.85,
            zorder=3,
        )

    # Always draw markers at their actual stored residual (never force 0.0 on jump states)
    plotted_markers: list[tuple[float, float]] = []
    if res_main.ok and res_main.diagnostics is not None:
        if res_alt is not None and res_alt.ok and res_alt.diagnostics is not None:
            res_u = res_main if opts.equilibrium == "upper" else res_alt
            res_l = res_alt if opts.equilibrium == "upper" else res_main
            for r_obj, tag in [(res_u, "A"), (res_l, "B")]:
                assert r_obj.diagnostics is not None
                px = r_obj.diagnostics.p_rmw / 100.0
                fy = r_obj.diagnostics.residual * f_scale
                is_true_root = abs(r_obj.diagnostics.residual) <= _JUMP_RESIDUAL_TOL_PA
                ax_fp.plot(
                    [px],
                    [fy],
                    "o" if is_true_root else "s",
                    ms=6.2,
                    color=FIG_INK if is_true_root else FIG_NEG_INK,
                    mec="#ffffff",
                    mew=0.9,
                    zorder=8,
                )
                ax_fp.annotate(
                    tag if is_true_root else f"{tag}*",
                    xy=(px, fy),
                    xytext=(-6, 6),
                    textcoords="offset points",
                    fontsize=8.8,
                    fontweight="bold",
                    color=FIG_INK if is_true_root else FIG_NEG_INK,
                    zorder=9,
                )
                plotted_markers.append((px, fy))
        else:
            px = res_main.diagnostics.p_rmw / 100.0
            fy = res_main.diagnostics.residual * f_scale
            is_true_root = abs(res_main.diagnostics.residual) <= _JUMP_RESIDUAL_TOL_PA
            lbl_m = f"root ({px:.2f} hPa)" if is_true_root else f"jump state ({px:.2f} hPa)"
            ax_fp.plot(
                [px],
                [fy],
                "o" if is_true_root else "D",
                ms=6.0,
                color=FIG_INK if is_true_root else FIG_ORANGE,
                mec="#ffffff",
                mew=0.9,
                label=lbl_m,
                zorder=8,
            )
            plotted_markers.append((px, fy))

    fin_cs = fp_curves.cape_star_j_kg[np.isfinite(fp_curves.cape_star_j_kg)]
    if len(fin_cs) > 0:
        w_top = max(50.0, float(np.max(fin_cs)) * 1.15)
        w_bot = min(-0.22 * w_top, float(np.min(fin_cs)) - 0.08 * w_top)
        ax_wc.set_ylim(w_bot, w_top)

    fin_f = fp_curves.f_pa[np.isfinite(fp_curves.f_pa)] * f_scale
    if len(fin_f) > 0:
        f_lo, f_hi = float(np.min(fin_f)), float(np.max(fin_f))
        pad_f = max(0.5, 0.14 * (f_hi - f_lo))
        ax_fp.set_ylim(min(-pad_f, f_lo - pad_f), max(pad_f, f_hi + pad_f))

    x_left_hpa = float(p_rmw_hpa[0])
    x_right_hpa = float(p_rmw_hpa[-1])
    total_x_span = abs(x_left_hpa - x_right_hpa)
    ax_wc.set_xlim(x_left_hpa, x_right_hpa)
    ax_wc.set_ylabel("work W_c (J/kg)", fontsize=8.6)
    ax_wc.set_title(
        "4. Candidate Branches & Fixed-Point Residual", loc="left", fontsize=9.8, fontweight="bold"
    )
    ax_fp.set_ylabel(f"F_c(p) = G_c(p) - p ({f_unit})", fontsize=8.6)
    ax_fp.set_xlabel("candidate eyewall pressure p_rmw (hPa, decreasing →)", fontsize=8.8)
    if ax_fp.get_legend_handles_labels()[0]:
        ax_fp.legend(
            loc="upper left",
            fontsize=7.2,
            frameon=True,
            facecolor="#ffffff",
            edgecolor=FIG_GRID,
        )

    # Optional tie-jump zoom inset in bottom-right quadrant when a compact jump sits near F = 0
    if (
        (st_enum == PotentialIntensityStatus.OK_OUTFLOW_AMBIGUOUS or res_alt is not None)
        and len(fp_curves.jump_indices) > 0
        and len(fin_f) > 0
        and total_x_span > 2.0
    ):
        best_j = int(
            min(
                fp_curves.jump_indices,
                key=lambda idx: min(abs(fp_curves.f_pa[idx - 1]), abs(fp_curves.f_pa[idx])),
            )
        )
        f1_j = float(fp_curves.f_pa[best_j - 1]) * f_scale
        f2_j = float(fp_curves.f_pa[best_j]) * f_scale
        y_lo_cur, y_hi_cur = ax_fp.get_ylim()
        p_tie_z = 0.5 * (float(p_rmw_hpa[best_j - 1]) + float(p_rmw_hpa[best_j]))

        local_jump_hpa = abs(f2_j - f1_j) / (100.0 * f_scale)
        dx_hpa = max(1.0, 2.2 * local_jump_hpa)
        if res_alt is not None and res_main.diagnostics and res_alt.diagnostics:
            sep = abs(res_main.diagnostics.p_rmw - res_alt.diagnostics.p_rmw) / 100.0
            if sep <= 0.25 * total_x_span:
                dx_hpa = max(dx_hpa, 1.55 * sep)
        dx_hpa = min(dx_hpa, 0.22 * total_x_span, max(0.5, p_tie_z - 1.0))

        # Ensure inset in [0.52..0.97, 0.08..0.49] does not cover any plotted root marker
        covers_marker = False
        for mx, my in plotted_markers:
            fx_norm = (x_left_hpa - mx) / total_x_span
            fy_norm = (my - y_lo_cur) / max(1e-9, y_hi_cur - y_lo_cur)
            if 0.48 <= fx_norm <= 0.99 and 0.04 <= fy_norm <= 0.54:
                covers_marker = True
                break

        if (
            f1_j * f2_j <= 0.0
            and abs(f2_j - f1_j) < 0.22 * abs(y_hi_cur - y_lo_cur)
            and not covers_marker
        ):
            ax_ins = ax_fp.inset_axes([0.52, 0.08, 0.45, 0.41])
            ax_ins.set_facecolor("#ffffff")
            for sp_name in ("top", "right", "left", "bottom"):
                ax_ins.spines[sp_name].set_color(FIG_GRAY)
                ax_ins.spines[sp_name].set_linewidth(0.6)
            ax_ins.tick_params(axis="both", colors=FIG_GRAY, labelsize=6.8, length=2.2, width=0.5)
            ax_ins.axhline(0.0, color=FIG_GRAY, lw=0.7, zorder=1)
            ax_ins.axvline(p_tie_z, color=FIG_GRID, lw=0.7, zorder=1)
            for br in fp_curves.branches:
                col, alpha_unsel = _branch_colors(br.role)
                bp_hpa = br.p_rmw_pa / 100.0
                fin_b = np.isfinite(br.work_j_kg)
                ax_ins.plot(
                    bp_hpa[fin_b],
                    br.f_pa[fin_b] * f_scale,
                    color=col,
                    lw=0.8,
                    alpha=alpha_unsel,
                    zorder=2,
                )
                sel = br.selected_mask & fin_b
                if np.any(sel):
                    idx_s = np.flatnonzero(sel)
                    splits_s = np.where(np.diff(idx_s) > 1)[0] + 1
                    for run in np.split(idx_s, splits_s):
                        ax_ins.plot(
                            bp_hpa[run], br.f_pa[run] * f_scale, color=col, lw=1.8, zorder=4
                        )
            ax_ins.plot(
                [p_rmw_hpa[best_j - 1], p_rmw_hpa[best_j]],
                [f1_j, f2_j],
                "--",
                color=FIG_GRAY,
                lw=0.85,
                zorder=3,
            )
            if res_main.ok and res_main.diagnostics is not None:
                if res_alt is not None and res_alt.ok and res_alt.diagnostics is not None:
                    res_u = res_main if opts.equilibrium == "upper" else res_alt
                    res_l = res_alt if opts.equilibrium == "upper" else res_main
                    for r_obj, tag in [(res_u, "A"), (res_l, "B")]:
                        assert r_obj.diagnostics is not None
                        px_i = r_obj.diagnostics.p_rmw / 100.0
                        fy_i = r_obj.diagnostics.residual * f_scale
                        if abs(px_i - p_tie_z) <= dx_hpa:
                            ax_ins.plot(
                                [px_i],
                                [fy_i],
                                "o",
                                ms=4.8,
                                color=FIG_INK,
                                mec="#ffffff",
                                mew=0.7,
                                zorder=8,
                            )
                            ax_ins.annotate(
                                tag,
                                xy=(px_i, fy_i),
                                xytext=(-4, 4),
                                textcoords="offset points",
                                fontsize=7.2,
                                fontweight="bold",
                                color=FIG_INK,
                                zorder=9,
                            )
                else:
                    px_i = res_main.diagnostics.p_rmw / 100.0
                    fy_i = res_main.diagnostics.residual * f_scale
                    is_true_r = abs(res_main.diagnostics.residual) <= _JUMP_RESIDUAL_TOL_PA
                    ax_ins.plot(
                        [px_i],
                        [fy_i],
                        "o" if is_true_r else "D",
                        ms=4.8,
                        color=FIG_INK if is_true_r else FIG_ORANGE,
                        mec="#ffffff",
                        mew=0.8,
                        zorder=8,
                    )
            ax_ins.set_xlim(p_tie_z + dx_hpa, p_tie_z - dx_hpa)
            ylo_i = min(f1_j, f2_j, 0.0)
            yhi_i = max(f1_j, f2_j, 0.0)
            ypad_i = max(0.15 * f_scale * 100.0, 0.45 * abs(yhi_i - ylo_i))
            ax_ins.set_ylim(ylo_i - ypad_i, yhi_i + ypad_i)
            ax_ins.set_title("zoom at tie", fontsize=7.0, color=FIG_GRAY, pad=2.0)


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
        from matplotlib.gridspec import GridSpec
        from matplotlib.ticker import NullFormatter, NullLocator, ScalarFormatter
    except ModuleNotFoundError as exc:  # pragma: no cover
        raise ModuleNotFoundError(
            "tcpyPI.plotting.plot_sounding requires 'matplotlib' to be installed."
        ) from exc

    if (mixing_ratio is None) == (specific_humidity is None):
        raise ValueError("Provide exactly one of 'mixing_ratio' or 'specific_humidity'.")

    hum_raw = mixing_ratio if mixing_ratio is not None else specific_humidity
    hum_name = "mixing_ratio" if mixing_ratio is not None else "specific_humidity"
    mags, _ = unwrap_pint_inputs(
        [
            ("sst", sst, "K"),
            ("msl", msl, "Pa"),
            ("p", p, "Pa"),
            ("t", t, "K"),
            (hum_name, hum_raw, "kg/kg"),
        ]
    )
    sst_f = float(np.asarray(mags[0], dtype=np.float64).item())
    msl_f = float(np.asarray(mags[1], dtype=np.float64).item())
    p_arr = np.asarray(mags[2], dtype=np.float64).ravel()
    t_arr = np.asarray(mags[3], dtype=np.float64).ravel()
    h_arr = np.asarray(mags[4], dtype=np.float64).ravel()

    if specific_humidity is not None:
        with np.errstate(divide="ignore", invalid="ignore"):
            r_arr = np.where(
                np.isnan(h_arr),
                np.nan,
                np.where((h_arr >= 0.0) & (h_arr < 1.0), h_arr / (1.0 - h_arr), np.inf),
            )
    else:
        r_arr = h_arr

    opts = options
    ptop_pa = float(opts.p_top)
    kw_hum = {"mixing_ratio": r_arr} if mixing_ratio is not None else {"specific_humidity": h_arr}

    res_main = potential_intensity(
        sst=sst_f,
        msl=msl_f,
        p=p_arr,
        t=t_arr,
        options=opts,
        thermo=thermo,
        diagnostics=True,
        **kw_hum,
    )
    st_enum = (
        res_main.status
        if isinstance(res_main.status, PotentialIntensityStatus)
        else PotentialIntensityStatus(int(np.asarray(res_main.status).item()))
    )

    has_multi = bool(
        st_enum == PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA
        or (res_main.diagnostics is not None and res_main.diagnostics.multiple_equilibria)
    )
    res_alt: PotentialIntensityResult | None = None
    if has_multi:
        alt_opts = (
            replace(opts, equilibrium="lower")
            if opts.equilibrium == "upper"
            else replace(opts, equilibrium="upper")
        )
        res_alt = potential_intensity(
            sst=sst_f,
            msl=msl_f,
            p=p_arr,
            t=t_arr,
            options=alt_opts,
            thermo=thermo,
            diagnostics=True,
            **kw_hum,
        )

    fin_p = np.isfinite(p_arr) & (p_arr > 0.0)
    if np.sum(fin_p) >= 2 and p_arr[fin_p][0] < p_arr[fin_p][-1]:
        p_plot = p_arr[::-1]
        t_plot = t_arr[::-1]
        r_plot = r_arr[::-1]
        h_plot = h_arr[::-1]
    else:
        p_plot, t_plot, r_plot, h_plot = p_arr, t_arr, r_arr, h_arr

    td_plot = _dewpoint_from_mixing_ratio(p_plot, np.maximum(0.0, r_plot), thermo)
    env, prep_code = prepare_sounding(
        np.ascontiguousarray(p_plot, dtype=np.float64),
        np.ascontiguousarray(t_plot, dtype=np.float64),
        np.ascontiguousarray(r_plot, dtype=np.float64),
        ptop_pa,
        opts.subsurface_nans == "skip",
        opts.missing_upper_humidity == "zero",
        thermo,
        np.empty(0, dtype=np.float64),
        False,
    )

    if fig is None:
        fig = plt.figure(figsize=figsize, dpi=140, facecolor="#ffffff")
    else:
        fig.clf()

    has_two_roots = bool(res_alt is not None and res_main.ok and res_alt.ok)
    top_rect = 0.77 if has_two_roots else 0.80
    gs = GridSpec(
        2,
        4,
        figure=fig,
        left=0.048,
        right=0.985,
        bottom=0.095,
        top=top_rect,
        wspace=0.19,
        hspace=0.16,
        height_ratios=[0.68, 1.32],
        width_ratios=[1.16, 0.88, 0.88, 1.18],
    )

    ax_prof = fig.add_subplot(gs[:, 0])
    ax_buoy = fig.add_subplot(gs[:, 1])
    ax_work = fig.add_subplot(gs[:, 2])
    ax_wc = fig.add_subplot(gs[0, 3])
    ax_fp = fig.add_subplot(gs[1, 3], sharex=ax_wc)

    badge_col = _status_badge_color(st_enum)
    hdr_title = title or "Bister & Emanuel (2002) Potential Intensity Sounding Diagnostics"
    fig.text(0.048, 0.955, hdr_title, fontsize=12.2, fontweight="bold", color=FIG_INK, va="top")
    fig.text(
        0.985,
        0.955,
        st_enum.name,
        fontsize=9.8,
        fontweight="bold",
        color="#ffffff",
        va="top",
        ha="right",
        bbox={"boxstyle": "round,pad=0.35", "facecolor": badge_col, "edgecolor": "none"},
    )
    if subtitle:
        fig.text(0.048, 0.920, subtitle, fontsize=9.0, color=FIG_GRAY, va="top")

    sst_txt = f"{sst_f - 273.15:.2f} °C ({sst_f:.2f} K)" if math.isfinite(sst_f) else f"{sst_f}"
    msl_txt = f"{msl_f / 100.0:.2f} hPa" if math.isfinite(msl_f) else f"{msl_f}"
    opt_txt = (
        f"Ck/Cd={opts.ck_cd:g}, pseudo={opts.pseudo_adiabatic}, "
        f"diss_heat={opts.dissipative_heating}, p_top={ptop_pa / 100.0:g} hPa"
    )
    if opts.sst_min is not None:
        opt_txt += f", sst_min={opts.sst_min:.2f} K"
    if opts.subsurface_nans != "reject":
        opt_txt += f", subsurface_nans={opts.subsurface_nans}"
    if opts.missing_upper_humidity != "reject":
        opt_txt += f", missing_upper_humidity={opts.missing_upper_humidity}"

    fig.text(
        0.048,
        0.892 if subtitle else 0.916,
        f"SST = {sst_txt}   |   MSL = {msl_txt}   |   Options: {opt_txt}",
        fontsize=8.6,
        color=FIG_GRAY,
        va="top",
    )

    y_sol = 0.858 if subtitle else 0.880
    if has_two_roots and res_alt is not None:
        res_u = res_main if opts.equilibrium == "upper" else res_alt
        res_l = res_alt if opts.equilibrium == "upper" else res_main
        for idx_s, (r_obj, base_lbl, col_s) in enumerate(
            [
                (res_u, "A (shallow, upper p)", FIG_BLUE),
                (res_l, "B (deep, lower p)", FIG_ORANGE),
            ]
        ):
            d = r_obj.diagnostics
            assert d is not None
            kind_lbl = (
                f"Solution {base_lbl}"
                if abs(d.residual) <= _JUMP_RESIDUAL_TOL_PA
                else f"Returned state {base_lbl}"
            )
            po_s = f"{r_obj.p_outflow / 100.0:.1f} hPa" if math.isfinite(r_obj.p_outflow) else "NaN"
            to_s = f"{r_obj.t_outflow:.1f} K" if math.isfinite(r_obj.t_outflow) else "NaN"
            line_s = (
                f"{kind_lbl}:   Vmax = {r_obj.vmax:.2f} m/s  |  "
                f"Pmin = {r_obj.pmin / 100.0:.2f} hPa  |  "
                f"P_rmw = {d.p_rmw / 100.0:.2f} hPa  |  Outflow = {po_s} ({to_s})  |  "
                f"CAPE* = {d.cape_star:.1f} J/kg, CAPE_b = {d.cape_boundary:.1f} J/kg  |  "
                f"|F| = {abs(d.residual):.2e} Pa"
            )
            fig.text(
                0.048,
                y_sol - 0.026 * idx_s,
                line_s,
                fontsize=8.6,
                fontweight="bold",
                color=col_s,
                va="top",
            )
    elif res_main.ok and res_main.diagnostics is not None:
        d = res_main.diagnostics
        po_s = (
            f"{res_main.p_outflow / 100.0:.1f} hPa" if math.isfinite(res_main.p_outflow) else "NaN"
        )
        to_s = f"{res_main.t_outflow:.1f} K" if math.isfinite(res_main.t_outflow) else "NaN"
        line_s = (
            f"Vmax = {res_main.vmax:.2f} m/s   |   Pmin = {res_main.pmin / 100.0:.2f} hPa   |   "
            f"P_rmw = {d.p_rmw / 100.0:.2f} hPa   |   Outflow = {po_s} ({to_s})   |   "
            f"CAPE* = {d.cape_star:.1f} J/kg, CAPE_b = {d.cape_boundary:.1f} J/kg, "
            f"CAPE_amb = {d.cape_ambient:.1f} J/kg   |   "
            f"|F| = {abs(d.residual):.2e} Pa ({d.evaluations} evals)"
        )
        fig.text(0.048, y_sol, line_s, fontsize=8.8, fontweight="bold", color=FIG_INK, va="top")
    else:
        fig.text(
            0.048,
            y_sol,
            f"No finite eyewall equilibrium returned ({st_enum.name} -> all float outputs NaN)",
            fontsize=8.8,
            fontweight="bold",
            color=badge_col,
            va="top",
        )

    prof_primary: ParcelProfileCurves | None = None
    prof_secondary: ParcelProfileCurves | None = None
    if prep_code == 0 and len(env.p) >= 2 and math.isfinite(sst_f) and math.isfinite(msl_f):
        p_ref = (
            float(res_main.diagnostics.p_rmw)
            if (res_main.ok and res_main.diagnostics is not None)
            else msl_f
        )
        p_launch = min(p_ref, float(env.p[0]))
        es_sst = saturation_vapor_pressure(sst_f, thermo)
        if es_sst < p_launch:
            r_sat = calc_mixing_ratio(es_sst, p_launch, thermo)
            prof_primary = trace_parcel_profile(
                t_parcel=sst_f,
                r_parcel=r_sat,
                p_parcel=p_launch,
                env=env,
                pseudo_adiabatic=opts.pseudo_adiabatic,
                thermo=thermo,
            )
        if res_alt is not None and res_alt.ok and res_alt.diagnostics is not None:
            p_launch_alt = min(float(res_alt.diagnostics.p_rmw), float(env.p[0]))
            if es_sst < p_launch_alt:
                r_sat_alt = calc_mixing_ratio(es_sst, p_launch_alt, thermo)
                prof_secondary = trace_parcel_profile(
                    t_parcel=sst_f,
                    r_parcel=r_sat_alt,
                    p_parcel=p_launch_alt,
                    env=env,
                    pseudo_adiabatic=opts.pseudo_adiabatic,
                    thermo=thermo,
                )

    p_hpa_plot = p_plot / 100.0
    nan_t_lvls = p_hpa_plot[~np.isfinite(t_plot)]
    nan_h_lvls = p_hpa_plot[np.isfinite(t_plot) & ~np.isfinite(h_plot)]
    neg_h_lvls = p_hpa_plot[np.isfinite(h_plot) & (h_plot < 0.0)]

    # Compute upper log-pressure extent from retained sounding top, ptop, and selected outflow(s)
    top_refs_hpa: list[float] = [50.0]
    if ptop_pa > 0.0:
        top_refs_hpa.append(ptop_pa / 100.0)
    if prep_code == 0 and len(env.p) > 0:
        top_refs_hpa.append(float(env.p[-1]) / 100.0)
    if prof_primary is not None:
        if math.isfinite(prof_primary.p_outflow_pa) and prof_primary.p_outflow_pa > 0.0:
            top_refs_hpa.append(prof_primary.p_outflow_pa / 100.0)
        for cand in prof_primary.candidates:
            top_refs_hpa.append(cand.p_lnb_pa / 100.0)
    if prof_secondary is not None and math.isfinite(prof_secondary.p_outflow_pa):
        top_refs_hpa.append(prof_secondary.p_outflow_pa / 100.0)
    for def_arr in (neg_h_lvls, nan_h_lvls, nan_t_lvls):
        fin_d = def_arr[np.isfinite(def_arr) & (def_arr > 0.0)]
        if len(fin_d) > 0:
            top_refs_hpa.append(float(np.min(fin_d)))

    y_top_hpa = max(1e-2, min(top_refs_hpa) * 0.78)
    y_bot_hpa = max(
        1025.0,
        (msl_f / 100.0 + 10.0) if math.isfinite(msl_f) else 1020.0,
        (float(np.nanmax(p_hpa_plot)) + 10.0) if len(p_hpa_plot) else 1020.0,
    )

    ax_prof.set_yscale("log")
    ax_prof.set_ylim(y_bot_hpa, y_top_hpa)
    ax_buoy.set_yscale("log")
    ax_buoy.set_ylim(y_bot_hpa, y_top_hpa)
    ax_work.set_yscale("log")
    ax_work.set_ylim(y_bot_hpa, y_top_hpa)

    candidate_ticks = (1000, 850, 700, 500, 300, 200, 150, 100, 50, 20, 10, 5, 2, 1, 0.5, 0.2, 0.1)
    yticks = [lv for lv in candidate_ticks if y_top_hpa <= lv <= y_bot_hpa]
    for ax_y in (ax_prof, ax_buoy, ax_work):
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

    _draw_skewt_panel(
        ax_prof,
        p_hpa_plot=p_hpa_plot,
        t_plot=t_plot,
        td_plot=td_plot,
        sst_f=sst_f,
        msl_f=msl_f,
        nan_t_lvls=nan_t_lvls,
        nan_h_lvls=nan_h_lvls,
        neg_h_lvls=neg_h_lvls,
        prof_primary=prof_primary,
        prof_secondary=prof_secondary,
        opts=opts,
        y_bot_hpa=y_bot_hpa,
        y_top_hpa=y_top_hpa,
    )
    _draw_buoyancy_panel(
        ax_buoy,
        prof_primary=prof_primary,
        prof_secondary=prof_secondary,
        opts=opts,
        st_enum=st_enum,
        y_top_hpa=y_top_hpa,
    )
    _draw_work_panel(
        ax_work,
        prof_primary=prof_primary,
        prof_secondary=prof_secondary,
        res_main=res_main,
        env=env,
        msl_f=msl_f,
        opts=opts,
        thermo=thermo,
        st_enum=st_enum,
        y_top_hpa=y_top_hpa,
    )

    fp_curves = (
        scan_fixed_point_curve(
            sst=sst_f,
            msl=msl_f,
            env=env,
            options=opts,
            thermo=thermo,
            p_min_scan_pa=p_min_scan_pa,
        )
        if (prep_code == 0 and len(env.p) >= 2 and math.isfinite(sst_f) and math.isfinite(msl_f))
        else None
    )
    _draw_branches_panel(
        ax_wc,
        ax_fp,
        fp_curves=fp_curves,
        res_main=res_main,
        res_alt=res_alt,
        opts=opts,
        st_enum=st_enum,
        badge_col=badge_col,
    )

    return fig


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
