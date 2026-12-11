"""Convective available potential energy (CAPE) and reversible-entropy parcel ascent.

All compiled routines in this module operate strictly in SI units (``K``, ``Pa``,
``kg/kg``, ``J/kg``). Parcel ascent conserves reversible total specific entropy
(Emanuel 1994, Eq. 4.5.9) smoothly across both unsaturated and saturated regimes,
integrating buoyancy work piecewise linearly in log pressure and selecting the
candidate level of neutral buoyancy attaining maximum positive work.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Literal, NamedTuple

import numpy as np

from ._numba import njit
from .constants import EMANUEL_THERMO, ThermoConstants
from .solvers import solve_saturated_temperature, solve_unsaturated_temperature
from .status import (
    PARCEL_MISSING_DATA,
    PARCEL_NO_BUOYANCY,
    PARCEL_OK,
    PARCEL_SOLVER_NONCONVERGENCE,
    PARCEL_TOP_TRUNCATED,
    PARCEL_UNPHYSICAL_INPUT,
    STATUS_MISSING_HUMIDITY,
    STATUS_MISSING_PRESSURE,
    STATUS_MISSING_SURFACE_HUMIDITY,
    STATUS_MISSING_TEMPERATURE,
    STATUS_UNPHYSICAL_INPUT,
    ParcelStatus,
)
from .thermodynamics import (
    density_temperature,
    latent_heat,
    saturation_vapor_pressure,
    total_entropy,
    vapor_pressure,
)
from .units import (
    as_float_array,
    unwrap_pint_inputs,
    unwrap_pint_scalar_or_none,
    validate_si_plausibility,
)

# Maximum allowed water-vapor supersaturation ratio (e_v / e_s <= 2.0, i.e. 200% RH) paired
# with a cold-level absolute sensor-noise allowance (r - r_sat <= 5e-4 kg/kg = 0.5 g/kg).
# Real ERA5 (max e/e_s = 1.11), MERRA-2 (max 1.30), and IGRA2 soundings stay well below 2.0;
# the 0.5 g/kg absolute allowance preserves cold upper-tropospheric/stratospheric sensor noise
# where e_s(T) is tiny while catching g/kg-read-as-kg/kg spikes aloft (e.g. 5.2 g/kg at 175 hPa).
_MAX_HUMIDITY_RH_RATIO: float = 2.0
_HUMIDITY_NOISE_ALLOWANCE: float = 5e-4


class Environment(NamedTuple):
    """Validated surface-first SI sounding column prepared for repeated parcel lifts."""

    p: np.ndarray
    log_p: np.ndarray
    T: np.ndarray
    R: np.ndarray
    Tv: np.ndarray
    t_min: float = math.nan


class Ascent(NamedTuple):
    """Result of lifting a single parcel through an :class:`Environment`."""

    cape: float
    t_outflow: float
    p_outflow: float
    status: int
    p_lfc: float
    p_next_plume: float


@dataclass(frozen=True, slots=True)
class ParcelResult:
    """Public result of :func:`lift_parcel`."""

    cape: Any
    t_outflow: Any
    p_outflow: Any
    status: ParcelStatus

    @property
    def ok(self) -> bool:
        """Return ``True`` when the parcel ascent succeeded (including zero buoyancy)."""
        return int(self.status) < 10


@njit
def _empty_environment() -> Environment:
    empty = np.empty(0, dtype=np.float64)
    return Environment(empty, empty, empty, empty, empty, math.nan)


@njit
def _has_unphysical_supersaturation(
    t_k: float,
    r_kg: float,
    p_pa: float,
    ev_pa: float,
    thermo: ThermoConstants,
) -> bool:
    """Return ``True`` when ``ev_pa < p_pa`` exceeds ``200% RH`` and ``0.5 g/kg`` excess."""
    if r_kg <= _HUMIDITY_NOISE_ALLOWANCE:
        return False
    es_pa = saturation_vapor_pressure(t_k, thermo)
    if ev_pa > _MAX_HUMIDITY_RH_RATIO * es_pa:
        r_sat = thermo.eps * es_pa / (p_pa - es_pa)
        if r_kg - r_sat > _HUMIDITY_NOISE_ALLOWANCE:
            return True
    return False


@njit
def prepare_sounding(
    p: np.ndarray,
    T: np.ndarray,
    R: np.ndarray,
    p_top: float,
    skip_subsurface_nans: bool,
    zero_missing_upper_humidity: bool,
    thermo: ThermoConstants,
    shared_log_p: np.ndarray,
    use_shared_p: bool,
) -> tuple[Environment, int]:
    """Validate and precompute a single column sounding in deterministic status order.

    Levels strictly above ``p_top`` (``p < p_top``) are discarded *before* checking
    ``T`` and ``R`` for missing values. Returns ``(env, 0)`` on success or
    ``(empty_env, status_code)`` with ``status_code in {20, 21, 22, 23, 24}``.
    """
    if use_shared_p:
        n_in = len(p)
        n_top = n_in
        ascending = False
        if n_top < 2:
            return _empty_environment(), STATUS_UNPHYSICAL_INPUT
    else:
        n_in = len(p)
        if n_in == 0:
            return _empty_environment(), STATUS_MISSING_PRESSURE
        for j in range(n_in):
            pj = p[j]
            if math.isnan(pj):
                return _empty_environment(), STATUS_MISSING_PRESSURE
            if not math.isfinite(pj) or pj <= 0.0:
                return _empty_environment(), STATUS_UNPHYSICAL_INPUT
        if n_in < 2:
            return _empty_environment(), STATUS_UNPHYSICAL_INPUT

        ascending = p[0] < p[1]
        if ascending:
            for j in range(1, n_in):
                if p[j] <= p[j - 1]:
                    return _empty_environment(), STATUS_UNPHYSICAL_INPUT
        else:
            for j in range(1, n_in):
                if p[j] >= p[j - 1]:
                    return _empty_environment(), STATUS_UNPHYSICAL_INPUT

        n_top = 0
        for j in range(n_in - 1, -1, -1):
            raw_j = (n_in - 1 - j) if ascending else j
            if p[raw_j] >= p_top:
                n_top = j + 1
                break
        if n_top < 2:
            return _empty_environment(), STATUS_UNPHYSICAL_INPUT

    if skip_subsurface_nans:
        first_valid = n_top
        for j in range(n_top):
            raw_j = (n_in - 1 - j) if ascending else j
            if not math.isnan(T[raw_j]):
                first_valid = j
                break
        if first_valid == n_top or (n_top - first_valid) < 2:
            return _empty_environment(), STATUS_MISSING_TEMPERATURE
    else:
        first_valid = 0
        raw_0 = (n_in - 1) if ascending else 0
        if math.isnan(T[raw_0]):
            return _empty_environment(), STATUS_MISSING_TEMPERATURE

    for j in range(first_valid, n_top):
        raw_j = (n_in - 1 - j) if ascending else j
        if math.isnan(T[raw_j]):
            return _empty_environment(), STATUS_MISSING_TEMPERATURE

    raw_first = (n_in - 1 - first_valid) if ascending else first_valid
    if math.isnan(R[raw_first]):
        return _empty_environment(), STATUS_MISSING_SURFACE_HUMIDITY

    if not zero_missing_upper_humidity:
        for j in range(first_valid + 1, n_top):
            raw_j = (n_in - 1 - j) if ascending else j
            if math.isnan(R[raw_j]):
                return _empty_environment(), STATUS_MISSING_HUMIDITY

    nlvl = n_top - first_valid
    p_clean = np.empty(nlvl, dtype=np.float64)
    log_p_arr = np.empty(nlvl, dtype=np.float64)
    t_clean = np.empty(nlvl, dtype=np.float64)
    r_clean = np.empty(nlvl, dtype=np.float64)
    tv_env = np.empty(nlvl, dtype=np.float64)

    t_min = math.inf
    for k in range(nlvl):
        j = first_valid + k
        raw_j = (n_in - 1 - j) if ascending else j
        tj = T[raw_j]
        if not math.isfinite(tj) or tj <= 100.0 or tj >= 400.0:
            return _empty_environment(), STATUS_UNPHYSICAL_INPUT

        rj = R[raw_j]
        if math.isnan(rj):
            rj = 0.0
        elif not math.isfinite(rj) or rj < 0.0 or rj >= 1.0:
            return _empty_environment(), STATUS_UNPHYSICAL_INPUT

        pj = p[raw_j]
        ev_j = vapor_pressure(rj, pj, thermo)
        if ev_j >= pj or _has_unphysical_supersaturation(tj, rj, pj, ev_j, thermo):
            return _empty_environment(), STATUS_UNPHYSICAL_INPUT

        p_clean[k] = pj
        log_p_arr[k] = shared_log_p[j] if use_shared_p else math.log(pj)
        t_clean[k] = tj
        r_clean[k] = rj
        tv_env[k] = density_temperature(tj, rj, rj, thermo)
        if tj < t_min:
            t_min = tj

    return (
        Environment(
            p=p_clean,
            log_p=log_p_arr,
            T=t_clean,
            R=r_clean,
            Tv=tv_env,
            t_min=t_min,
        ),
        0,
    )


@njit
def equilibrate_parcel_launch(
    t_parcel: float,
    r_parcel: float,
    p_parcel: float,
    s_parcel: float,
    thermo: ThermoConstants,
) -> tuple[float, float, bool]:
    """Equilibrate a supersaturated launch parcel at ``p_parcel`` conserving ``s_parcel``.

    Unsaturated and saturated parcels (``e_v <= e_s(T)`` up to float64 rounding) return
    ``(t_parcel, r_parcel, True)`` unchanged with zero Newton iterations. A supersaturated
    launch (e.g. near-saturated boundary air evaluated with ``p_msl`` vapor pressure) is replaced
    by the equilibrium state of entropy ``s_parcel`` and total water ``r_parcel`` at ``p_parcel``,
    chosen with the same ``bolton_saturation_threshold`` test as ``step_parcel_level``, so the
    launch state joins the level steps continuously as the launch crosses a sounding level.

    That state is saturated, with the excess vapor condensed, at ordinary pressures. Because
    ``total_entropy`` clamps the relative humidity at one, it is unsaturated and warmer than the
    parcel when ``r_parcel`` is large (launch pressures within a few times ``e_v``).
    """
    if r_parcel <= 0.0:
        return t_parcel, r_parcel, True
    es_p = saturation_vapor_pressure(t_parcel, thermo)
    ev_p = vapor_pressure(r_parcel, p_parcel, thermo)
    if ev_p <= es_p * (1.0 + 1e-14):
        return t_parcel, r_parcel, True
    ev_p, log_ev_ratio, t_sat, s_sat_at_tsat = bolton_saturation_threshold(
        p_parcel, r_parcel, thermo
    )
    if s_parcel >= s_sat_at_tsat:
        t_unsat, converged = solve_unsaturated_temperature(
            s_parcel, p_parcel, ev_p, r_parcel, log_ev_ratio, t_sat, t_sat, thermo
        )
        return t_unsat, r_parcel, converged
    return solve_saturated_temperature(s_parcel, p_parcel, r_parcel, t_parcel, thermo)


@njit
def integrate_layer_buoyancy(
    work: float,
    b_lower: float,
    b_upper: float,
    depth: float,
    rd: float,
) -> tuple[float, float, float]:
    """Integrate piecewise-linear-in-``log p`` buoyancy across one layer.

    Returns ``(work_next, peak_in_layer, cross_fraction)``, where ``cross_fraction`` is the
    zero-crossing fraction in ``(0, 1]`` when ``b_lower > 0`` and ``b_upper <= 0`` (an LNB
    candidate) and ``nan`` otherwise.
    """
    work_next = work + 0.5 * rd * depth * (b_lower + b_upper)
    if b_lower > 0.0 and b_upper <= 0.0:
        fraction = b_lower / (b_lower - b_upper)
        peak = work + 0.5 * rd * depth * fraction * b_lower
        return work_next, peak, fraction
    return work_next, max(work, work_next), math.nan


@njit
def bolton_saturation_threshold(
    pj: float,
    r_parcel: float,
    thermo: ThermoConstants,
) -> tuple[float, float, float, float]:
    """Return ``(ev_j, log_ev_ratio, t_sat, s_sat_at_tsat)`` for Bolton LCL testing at ``pj``."""
    ev_j = vapor_pressure(r_parcel, pj, thermo)
    log_ev_ratio = math.log(ev_j / thermo.es0)
    tsat_c = thermo.bolton_b * log_ev_ratio / (thermo.bolton_a - log_ev_ratio)
    t_sat = tsat_c + thermo.t_freeze
    s_sat_at_tsat = (
        (thermo.cpd + r_parcel * thermo.cl) * math.log(t_sat)
        - thermo.rd * math.log(pj - ev_j)
        + latent_heat(t_sat, thermo) * r_parcel / t_sat
    )
    return ev_j, log_ev_ratio, t_sat, s_sat_at_tsat


@njit
def step_parcel_level(
    pj: float,
    log_pj: float,
    t_parcel: float,
    r_parcel: float,
    p_parcel: float,
    log_pp: float,
    s_parcel: float,
    kappa_dry: float,
    kappa_moist: float,
    t_prev: float,
    r_prev: float,
    log_p_prev: float,
    thermo: ThermoConstants,
) -> tuple[float, float, bool]:
    """Solve parcel ``(T, r_vapor, converged)`` at pressure ``pj`` conserving ``s_parcel``."""
    if pj == p_parcel:
        return equilibrate_parcel_launch(t_parcel, r_parcel, p_parcel, s_parcel, thermo)
    if r_parcel == 0.0:
        return t_parcel * math.exp(kappa_dry * (log_pj - log_pp)), 0.0, True

    ev_j, log_ev_ratio, t_sat, s_sat_at_tsat = bolton_saturation_threshold(pj, r_parcel, thermo)

    if s_parcel >= s_sat_at_tsat:
        t_poisson = t_parcel * math.exp(kappa_moist * (log_pj - log_pp))
        t_guess = t_poisson if t_poisson > t_sat else t_sat
        tg, converged = solve_unsaturated_temperature(
            s_parcel,
            pj,
            ev_j,
            r_parcel,
            log_ev_ratio,
            t_sat,
            t_guess,
            thermo,
        )
        return tg, r_parcel, converged

    # One-step moist-adiabatic predictor warm-started from the level below.
    dlnp = log_pj - log_p_prev
    lv_prev = latent_heat(t_prev, thermo)
    denom_ma = thermo.cpd + (lv_prev * lv_prev * r_prev) / (thermo.rv * t_prev * t_prev)
    t_pred = t_prev + dlnp * (thermo.rd * t_prev + lv_prev * r_prev) / denom_ma
    t_guess = t_pred if t_pred < t_sat else (t_sat - 1e-6)
    return solve_saturated_temperature(
        s_parcel,
        pj,
        r_parcel,
        t_guess,
        thermo,
    )


@njit
def lift_parcel_prepared(
    t_parcel: float,
    r_parcel: float,
    p_parcel: float,
    env: Environment,
    pseudo_adiabatic: bool = False,
    thermo: ThermoConstants = EMANUEL_THERMO,
) -> Ascent:
    """Lift a parcel through a pre-validated :class:`Environment` without heap allocations."""
    if math.isnan(t_parcel) or math.isnan(r_parcel) or math.isnan(p_parcel):
        return Ascent(math.nan, math.nan, math.nan, PARCEL_MISSING_DATA, math.nan, math.nan)
    if (
        not math.isfinite(t_parcel)
        or not math.isfinite(r_parcel)
        or not math.isfinite(p_parcel)
        or t_parcel <= 100.0
        or t_parcel >= 400.0
        or r_parcel < 0.0
        or p_parcel <= 0.0
    ):
        return Ascent(math.nan, math.nan, math.nan, PARCEL_UNPHYSICAL_INPUT, math.nan, math.nan)

    if (
        saturation_vapor_pressure(t_parcel, thermo) >= p_parcel
        or vapor_pressure(r_parcel, p_parcel, thermo) >= p_parcel
    ):
        return Ascent(math.nan, math.nan, math.nan, PARCEL_UNPHYSICAL_INPUT, math.nan, math.nan)

    nlvl = len(env.p)
    jmin = nlvl
    for j in range(nlvl):
        if env.p[j] <= p_parcel:
            jmin = j
            break
    if jmin == nlvl:
        return Ascent(0.0, math.nan, math.nan, PARCEL_NO_BUOYANCY, math.nan, math.nan)

    log_pp = math.log(p_parcel)
    s_parcel = total_entropy(t_parcel, r_parcel, p_parcel, thermo)
    kappa_dry = thermo.rd / thermo.cpd
    kappa_moist = (thermo.rd + r_parcel * thermo.rv) / (thermo.cpd + r_parcel * thermo.cpv)

    # Interpolate environmental density temperature and temperature at launch pressure in log(p).
    tv_pp = env.Tv[jmin]
    t_lower = env.T[jmin]
    if jmin > 0:
        weight = (log_pp - env.log_p[jmin]) / (env.log_p[jmin - 1] - env.log_p[jmin])
        tv_pp += weight * (env.Tv[jmin - 1] - env.Tv[jmin])
        t_lower += weight * (env.T[jmin - 1] - env.T[jmin])

    t_launch, r_vap_launch, ok_launch = equilibrate_parcel_launch(
        t_parcel, r_parcel, p_parcel, s_parcel, thermo
    )
    if not ok_launch:
        return Ascent(
            math.nan,
            math.nan,
            math.nan,
            PARCEL_SOLVER_NONCONVERGENCE,
            math.nan,
            math.nan,
        )

    log_p_lower = log_pp
    r_tot_launch = r_vap_launch if pseudo_adiabatic else r_parcel
    b_lower = density_temperature(t_launch, r_tot_launch, r_vap_launch, thermo) - tv_pp
    work = 0.0
    cape_max = 0.0
    t_outflow = math.nan
    p_outflow = math.nan
    cur_lfc = p_parcel if b_lower > 0.0 else math.nan
    winning_lfc = math.nan
    next_plume_lfc = math.nan

    t_prev = t_launch
    r_prev = r_vap_launch
    log_p_prev = log_pp

    for j in range(jmin, nlvl):
        pj = env.p[j]
        log_pj = env.log_p[j]

        tg, rg, converged = step_parcel_level(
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
            log_p_prev,
            thermo,
        )
        if not converged:
            return Ascent(
                math.nan,
                math.nan,
                math.nan,
                PARCEL_SOLVER_NONCONVERGENCE,
                math.nan,
                math.nan,
            )

        t_prev = tg
        r_prev = rg
        log_p_prev = log_pj

        r_total_parcel = rg if pseudo_adiabatic else r_parcel
        b_upper = density_temperature(tg, r_total_parcel, rg, thermo) - env.Tv[j]
        depth = log_p_lower - log_pj

        work_next, peak, fraction = integrate_layer_buoyancy(
            work, b_lower, b_upper, depth, thermo.rd
        )
        if b_lower <= 0.0 and b_upper > 0.0:
            frac_lfc = b_lower / (b_lower - b_upper)
            cur_lfc = pj * math.exp((1.0 - frac_lfc) * depth)
            if cape_max > 0.0 and math.isnan(next_plume_lfc):
                next_plume_lfc = cur_lfc
        elif not math.isnan(fraction):
            if peak > cape_max:
                cape_max = peak
                p_outflow = pj * math.exp((1.0 - fraction) * depth)
                t_outflow = t_lower + fraction * (env.T[j] - t_lower)
                winning_lfc = cur_lfc
                next_plume_lfc = math.nan
            cur_lfc = math.nan

        work = work_next
        log_p_lower = log_pj
        b_lower = b_upper
        t_lower = env.T[j]

    top_truncated = False
    if b_lower > 0.0 and work > cape_max:
        cape_max = work
        t_outflow = t_lower
        p_outflow = env.p[nlvl - 1]
        winning_lfc = cur_lfc
        next_plume_lfc = math.nan
        top_truncated = True

    if cape_max <= 0.0:
        return Ascent(0.0, math.nan, math.nan, PARCEL_NO_BUOYANCY, math.nan, math.nan)
    if top_truncated:
        return Ascent(
            cape_max,
            t_outflow,
            p_outflow,
            PARCEL_TOP_TRUNCATED,
            winning_lfc,
            next_plume_lfc,
        )
    return Ascent(cape_max, t_outflow, p_outflow, PARCEL_OK, winning_lfc, next_plume_lfc)


def lift_parcel(
    *,
    t_parcel: Any,
    p_parcel: Any,
    p: Any,
    t: Any,
    r_parcel: Any = None,
    q_parcel: Any = None,
    mixing_ratio: Any = None,
    specific_humidity: Any = None,
    pseudo_adiabatic: bool = False,
    p_top: Any = 5000.0,
    subsurface_nans: Literal["reject", "skip"] = "reject",
    missing_upper_humidity: Literal["reject", "zero"] = "reject",
    thermo: ThermoConstants = EMANUEL_THERMO,
) -> ParcelResult:
    """Compute parcel CAPE, outflow temperature, and outflow pressure for one SI sounding.

    Parameters
    ----------
    t_parcel
        Parcel launch temperature in ``K`` (or ``pint.Quantity``).
    p_parcel
        Parcel launch pressure in ``Pa`` (or ``pint.Quantity``).
    p
        1D environmental pressure profile in ``Pa`` (ascending or descending).
    t
        1D environmental temperature profile in ``K``.
    r_parcel, q_parcel
        Provide **exactly one** of parcel water-vapor mixing ratio ``r_parcel`` or
        specific humidity ``q_parcel`` in ``kg/kg``.
    mixing_ratio, specific_humidity
        Provide **exactly one** of environmental ``mixing_ratio`` or
        ``specific_humidity`` in ``kg/kg``.
    pseudo_adiabatic
        If ``False`` (default), retain condensate loading (reversible ascent);
        if ``True``, fallout all condensate immediately (pseudo-adiabatic ascent).
    p_top
        Inclusive upper-level pressure cutoff in ``Pa`` (default ``5000.0 Pa`` = ``50 hPa``).
        :class:`PotentialIntensityOptions` says how low it may be set.
    subsurface_nans
        ``"reject"`` (default) or ``"skip"`` leading ``NaN`` levels at high pressure.
    missing_upper_humidity
        ``"reject"`` (default) or ``"zero"`` missing humidity values above launch.
    thermo
        Thermodynamic constants preset (default :data:`EMANUEL_THERMO`).
    """
    if (r_parcel is None) == (q_parcel is None):
        raise ValueError("Provide exactly one of 'r_parcel' or 'q_parcel'.")
    if (mixing_ratio is None) == (specific_humidity is None):
        raise ValueError("Provide exactly one of 'mixing_ratio' or 'specific_humidity'.")
    if subsurface_nans not in ("reject", "skip"):
        raise ValueError(f"subsurface_nans must be 'reject' or 'skip', got {subsurface_nans!r}.")
    if missing_upper_humidity not in ("reject", "zero"):
        raise ValueError(
            f"missing_upper_humidity must be 'reject' or 'zero', got {missing_upper_humidity!r}."
        )

    parcel_hum_raw = r_parcel if r_parcel is not None else q_parcel
    parcel_hum_name = "r_parcel" if r_parcel is not None else "q_parcel"
    env_hum_raw = mixing_ratio if mixing_ratio is not None else specific_humidity
    env_hum_name = "mixing_ratio" if mixing_ratio is not None else "specific_humidity"

    mags, registry = unwrap_pint_inputs(
        [
            ("t_parcel", t_parcel, "K"),
            ("p_parcel", p_parcel, "Pa"),
            ("p", p, "Pa"),
            ("t", t, "K"),
            (parcel_hum_name, parcel_hum_raw, "kg/kg"),
            (env_hum_name, env_hum_raw, "kg/kg"),
        ]
    )
    tp_val, pp_val, p_raw, t_raw, ph_raw, eh_raw = mags
    p_top_pa = float(unwrap_pint_scalar_or_none(p_top, "Pa", "p_top") or 0.0)

    p_arr = as_float_array(p_raw)
    t_arr = as_float_array(t_raw)
    eh_arr = as_float_array(eh_raw)
    if p_arr.ndim != 1 or t_arr.ndim != 1 or eh_arr.ndim != 1:
        raise ValueError("lift_parcel expects 1D sounding arrays for 'p', 't', and humidity.")
    if not (p_arr.shape == t_arr.shape == eh_arr.shape):
        raise ValueError(
            f"Sounding array shapes must match; got p={p_arr.shape}, t={t_arr.shape}, "
            f"{env_hum_name}={eh_arr.shape}."
        )

    tp_f = float(as_float_array(tp_val))
    pp_f = float(as_float_array(pp_val))
    ph_f = float(as_float_array(ph_raw))

    if registry is None:
        validate_si_plausibility(
            temperatures=[("t_parcel", np.asarray(tp_f, dtype=np.float64)), ("t", t_arr)],
            pressures=[("p_parcel", np.asarray(pp_f, dtype=np.float64)), ("p", p_arr)],
            humidities=[
                (parcel_hum_name, np.asarray(ph_f, dtype=np.float64)),
                (env_hum_name, eh_arr),
            ],
            caller="lift_parcel()",
        )

    if r_parcel is not None:
        rp_f = ph_f if (math.isnan(ph_f) or (0.0 <= ph_f < 1.0)) else math.inf
    elif math.isnan(ph_f):
        rp_f = math.nan
    elif 0.0 <= ph_f < 1.0:
        rp_v = ph_f / (1.0 - ph_f)
        rp_f = rp_v if rp_v < 1.0 else math.inf
    else:
        rp_f = math.inf

    if (
        math.isfinite(tp_f)
        and math.isfinite(rp_f)
        and math.isfinite(pp_f)
        and 100.0 < tp_f < 400.0
        and pp_f > 0.0
    ):
        ev_pub = vapor_pressure(rp_f, pp_f, thermo)
        if ev_pub < pp_f and _has_unphysical_supersaturation(tp_f, rp_f, pp_f, ev_pub, thermo):
            rp_f = math.inf

    if specific_humidity is not None:
        with np.errstate(divide="ignore", invalid="ignore"):
            r_arr = np.where(
                np.isnan(eh_arr),
                np.nan,
                np.where((eh_arr >= 0.0) & (eh_arr < 1.0), eh_arr / (1.0 - eh_arr), np.inf),
            )
    else:
        r_arr = eh_arr

    # Auto-reverse ascending 1D pressure profiles when finite and strictly increasing.
    if p_arr.size >= 2 and not np.any(np.isnan(p_arr)):
        diffs = np.diff(p_arr)
        if np.all(diffs > 0.0):
            p_arr = p_arr[::-1]
            t_arr = t_arr[::-1]
            r_arr = r_arr[::-1]
        elif not np.all(diffs < 0.0):
            raise ValueError("1D pressure profile 'p' must be strictly monotonic.")

    p_c = np.ascontiguousarray(p_arr, dtype=np.float64)
    t_c = np.ascontiguousarray(t_arr, dtype=np.float64)
    r_c = np.ascontiguousarray(r_arr, dtype=np.float64)
    empty_log_p = np.empty(0, dtype=np.float64)

    env, prep_code = prepare_sounding(
        p_c,
        t_c,
        r_c,
        p_top_pa,
        subsurface_nans == "skip",
        missing_upper_humidity == "zero",
        thermo,
        empty_log_p,
        False,
    )
    if prep_code != 0:
        cape_status = (
            ParcelStatus.UNPHYSICAL_INPUT
            if prep_code == STATUS_UNPHYSICAL_INPUT
            else ParcelStatus.MISSING_DATA
        )
        ascent = Ascent(math.nan, math.nan, math.nan, int(cape_status), math.nan, math.nan)
    else:
        ascent = lift_parcel_prepared(
            tp_f,
            rp_f,
            pp_f,
            env,
            bool(pseudo_adiabatic),
            thermo,
        )

    status_enum = ParcelStatus(ascent.status)
    if registry is not None:
        return ParcelResult(
            cape=registry.Quantity(ascent.cape, "J / kg"),
            t_outflow=registry.Quantity(ascent.t_outflow, "K"),
            p_outflow=registry.Quantity(ascent.p_outflow, "Pa"),
            status=status_enum,
        )
    return ParcelResult(
        cape=float(ascent.cape),
        t_outflow=float(ascent.t_outflow),
        p_outflow=float(ascent.p_outflow),
        status=status_enum,
    )
