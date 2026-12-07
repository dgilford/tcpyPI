"""Private compiled helpers for reproducible exotic-sounding corpus surveys."""

from __future__ import annotations

import math

import numpy as np

from ._numba import njit
from .constants import EMANUEL_THERMO, ThermoConstants
from .parcel import (
    equilibrate_parcel_launch,
    integrate_layer_buoyancy,
    prepare_sounding,
    step_parcel_level,
)
from .thermodynamics import (
    density_temperature,
    mixing_ratio,
    saturation_vapor_pressure,
    total_entropy,
)

__all__ = ["count_ok_bimodal_flat", "count_positive_outflow_candidates"]


@njit
def count_positive_outflow_candidates(
    sst: float,
    p_rmw: float,
    p: np.ndarray,
    t: np.ndarray,
    r: np.ndarray,
    p_top: float = 5000.0,
    pseudo_adiabatic: bool = False,
    thermo: ThermoConstants = EMANUEL_THERMO,
) -> int:
    """Count positive-work candidate LNB outflows of the sea-surface parcel at ``p_rmw``."""
    empty_lp = np.empty(0, dtype=np.float64)
    env, prep_code = prepare_sounding(p, t, r, p_top, False, False, thermo, empty_lp, False)
    if prep_code != 0 or len(env.p) < 2:
        return 0

    p_parcel = p_rmw if p_rmw < env.p[0] else env.p[0]
    es_sst = saturation_vapor_pressure(sst, thermo)
    if not math.isfinite(p_parcel) or p_parcel <= es_sst:
        return 0
    r_parcel = mixing_ratio(es_sst, p_parcel, thermo)

    nlvl = len(env.p)
    jmin = nlvl
    for j in range(nlvl):
        if env.p[j] <= p_parcel:
            jmin = j
            break
    if jmin == nlvl:
        return 0

    log_pp = math.log(p_parcel)
    s_parcel = total_entropy(sst, r_parcel, p_parcel, thermo)
    kappa_dry = thermo.rd / thermo.cpd
    kappa_moist = (thermo.rd + r_parcel * thermo.rv) / (thermo.cpd + r_parcel * thermo.cpv)

    tv_pp = env.Tv[jmin]
    if jmin > 0:
        w = (log_pp - env.log_p[jmin]) / (env.log_p[jmin - 1] - env.log_p[jmin])
        tv_pp += w * (env.Tv[jmin - 1] - env.Tv[jmin])

    t_launch, r_vap_launch, ok_launch = equilibrate_parcel_launch(
        sst, r_parcel, p_parcel, s_parcel, thermo
    )
    if not ok_launch:
        return 0

    r_tot0 = r_vap_launch if pseudo_adiabatic else r_parcel
    b_lower = density_temperature(t_launch, r_tot0, r_vap_launch, thermo) - tv_pp
    log_p_lower = log_pp
    work = 0.0
    t_prev = t_launch
    r_prev = r_vap_launch
    lp_prev = log_pp
    n_candidates = 0

    for j in range(jmin, nlvl):
        pj = env.p[j]
        log_pj = env.log_p[j]
        if pj == p_parcel:
            continue
        tg, rg, ok_step = step_parcel_level(
            pj,
            log_pj,
            sst,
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
        if not ok_step:
            return 0
        t_prev, r_prev, lp_prev = tg, rg, log_pj
        r_tot = rg if pseudo_adiabatic else r_parcel
        b_upper = density_temperature(tg, r_tot, rg, thermo) - env.Tv[j]
        depth = log_p_lower - log_pj
        work_next, peak, frac_lnb = integrate_layer_buoyancy(
            work, b_lower, b_upper, depth, thermo.rd
        )
        if not math.isnan(frac_lnb) and peak > 0.0:
            n_candidates += 1
        work = work_next
        log_p_lower = log_pj
        b_lower = b_upper

    if b_lower > 0.0 and work > 0.0:
        n_candidates += 1
    return n_candidates


@njit
def count_ok_bimodal_flat(
    status_flat: np.ndarray,
    sst_flat: np.ndarray,
    p_rmw_flat: np.ndarray,
    p_pa: np.ndarray,
    t_cols: np.ndarray,
    q_cols: np.ndarray,
    ok_code: int,
    p_top: float = 5000.0,
    thermo: ThermoConstants = EMANUEL_THERMO,
) -> int:
    """Count ``OK`` columns whose sea-surface parcel has ``>= 2`` positive-work LNB candidates."""
    n_col = len(status_flat)
    n_lvl = len(p_pa)
    r_buf = np.empty(n_lvl, dtype=np.float64)
    bimodal = 0
    for i in range(n_col):
        if int(status_flat[i]) != ok_code:
            continue
        for k in range(n_lvl):
            qv = q_cols[i, k]
            r_buf[k] = qv / (1.0 - qv) if (math.isfinite(qv) and 0.0 <= qv < 1.0) else math.nan
        n_cands = count_positive_outflow_candidates(
            sst_flat[i], p_rmw_flat[i], p_pa, t_cols[i], r_buf, p_top, False, thermo
        )
        if n_cands >= 2:
            bimodal += 1
    return bimodal
