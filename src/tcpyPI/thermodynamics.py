"""Pure scalar SI moist thermodynamics for potential intensity calculations.

Every function in this module takes and returns strict SI units:
- Temperature ``T``: kelvin (K)
- Pressure ``p``, vapor pressure ``e``: pascal (Pa)
- Mixing ratio ``r``, specific humidity ``q``: kg / kg
- Latent heat: J / kg
- Specific entropy: J / (kg * K) per unit mass of dry air (Emanuel 1994, Eq. 4.5.9)
"""

from __future__ import annotations

import math

from ._numba import njit
from .constants import EMANUEL_THERMO, ThermoConstants


@njit
def saturation_vapor_pressure(T: float, thermo: ThermoConstants = EMANUEL_THERMO) -> float:
    """Bolton (1980) saturation vapor pressure over liquid water (Pa) at temperature ``T`` (K)."""
    tc = T - thermo.t_freeze
    return thermo.es0 * math.exp(thermo.bolton_a * tc / (thermo.bolton_b + tc))


@njit
def dln_es_dT(T: float, thermo: ThermoConstants = EMANUEL_THERMO) -> float:
    """Exact derivative ``d(ln e_s)/dT`` (1/K) of :func:`saturation_vapor_pressure`."""
    denom = thermo.bolton_b + (T - thermo.t_freeze)
    return (thermo.bolton_a * thermo.bolton_b) / (denom * denom)


@njit
def boiling_temperature(p: float, thermo: ThermoConstants = EMANUEL_THERMO) -> float:
    """Exact inverse temperature ``T`` (K) where ``saturation_vapor_pressure(T) == p`` (Pa)."""
    log_ratio = math.log(p / thermo.es0)
    tc = thermo.bolton_b * log_ratio / (thermo.bolton_a - log_ratio)
    return tc + thermo.t_freeze


@njit
def dewpoint_temperature(e: float, thermo: ThermoConstants = EMANUEL_THERMO) -> float:
    """Exact saturation (dewpoint) temperature ``T`` (K) for partial vapor pressure ``e`` (Pa)."""
    return boiling_temperature(e, thermo)


@njit
def vapor_pressure(r: float, p: float, thermo: ThermoConstants = EMANUEL_THERMO) -> float:
    """Water-vapor partial pressure ``e`` (Pa) from mixing ratio ``r`` (kg/kg) and ``p`` (Pa)."""
    return r * p / (thermo.eps + r)


@njit
def mixing_ratio(e: float, p: float, thermo: ThermoConstants = EMANUEL_THERMO) -> float:
    """Water-vapor mixing ratio ``r`` (kg/kg) from vapor pressure ``e`` (Pa) and ``p`` (Pa)."""
    return thermo.eps * e / (p - e)


@njit
def specific_humidity_to_mixing_ratio(q: float) -> float:
    """Convert specific humidity ``q = m_v / (m_d + m_v)`` to mixing ratio ``r = q / (1 - q)``."""
    if math.isnan(q):
        return math.nan
    if not math.isfinite(q) or q < 0.0:
        return -math.inf
    if q >= 1.0:
        return math.inf
    return q / (1.0 - q)


@njit
def latent_heat(T: float, thermo: ThermoConstants = EMANUEL_THERMO) -> float:
    """Temperature-dependent latent heat of vaporization ``L_v(T)`` (J/kg)."""
    return thermo.lv0 + thermo.cpvmcl * (T - thermo.t_freeze)


@njit
def density_temperature(
    T: float,
    r_total: float,
    r_vapor: float,
    thermo: ThermoConstants = EMANUEL_THERMO,
) -> float:
    """Density temperature ``T_rho`` (K) accounting for vapor buoyancy and condensate loading."""
    return T * (1.0 + r_vapor / thermo.eps) / (1.0 + r_total)


@njit
def total_entropy(
    T: float,
    r: float,
    p: float,
    thermo: ThermoConstants = EMANUEL_THERMO,
) -> float:
    """Reversible specific entropy per unit mass of dry air (J/(kg*K); Emanuel 1994, Eq. 4.5.9).

    Handles the dry limit ``r == 0`` analytically without ``0 * log(0)`` indeterminacy,
    and clamps relative humidity at ``1.0`` if supersaturated.
    """
    if r <= 0.0:
        return thermo.cpd * math.log(T) - thermo.rd * math.log(p)
    ev = vapor_pressure(r, p, thermo)
    es = saturation_vapor_pressure(T, thermo)
    rh = ev / es
    if rh > 1.0:
        rh = 1.0
    lv = latent_heat(T, thermo)
    return (
        (thermo.cpd + r * thermo.cl) * math.log(T)
        - thermo.rd * math.log(p - ev)
        + lv * r / T
        - r * thermo.rv * math.log(rh)
    )


@njit
def saturated_entropy_and_derivative(
    T: float,
    p: float,
    r_total: float,
    thermo: ThermoConstants = EMANUEL_THERMO,
) -> tuple[float, float, float]:
    """Return ``(s_sat, ds_sat_dT, r_sat)`` at ``(T, p)`` for total water ``r_total`` (kg/kg).

    Requires ``T`` strictly below :func:`boiling_temperature` so ``p - e_s(T) > 0``.
    ``ds_sat_dT`` is the exact analytical derivative in ``T`` at fixed ``(p, r_total)``.
    """
    tc = T - thermo.t_freeze
    denom = thermo.bolton_b + tc
    es = thermo.es0 * math.exp(thermo.bolton_a * tc / denom)
    p_dry = p - es
    r_sat = thermo.eps * es / p_dry
    lv = thermo.lv0 + thermo.cpvmcl * tc

    s_sat = (
        (thermo.cpd + r_total * thermo.cl) * math.log(T)
        - thermo.rd * math.log(p_dry)
        + lv * r_sat / T
    )

    dlnes = (thermo.bolton_a * thermo.bolton_b) / (denom * denom)
    dr_dT = r_sat * (p / p_dry) * dlnes
    ds_dT = (
        (thermo.cpd + r_total * thermo.cl) / T
        + (thermo.rd * es / p_dry) * dlnes
        + (thermo.cpvmcl * r_sat + lv * dr_dT) / T
        - (lv * r_sat) / (T * T)
    )
    return s_sat, ds_dT, r_sat


@njit
def unsaturated_entropy_and_derivative(
    T: float,
    p_dry: float,
    r_vapor: float,
    log_ev_ratio: float,
    thermo: ThermoConstants = EMANUEL_THERMO,
) -> tuple[float, float]:
    """Return ``(s_unsat, ds_unsat_dT)`` for an unsaturated parcel with ``T >= T_dew(e_v)``.

    Uses ``ln(e_s / e_v) = a * T_C / (b + T_C) - ln(e_v / es0)`` directly to avoid
    redundant ``exp``/``log`` evaluations on each Newton step.
    """
    tc = T - thermo.t_freeze
    denom = thermo.bolton_b + tc
    lv = thermo.lv0 + thermo.cpvmcl * tc
    s_unsat = (
        (thermo.cpd + r_vapor * thermo.cl) * math.log(T)
        - thermo.rd * math.log(p_dry)
        + lv * r_vapor / T
        + r_vapor * thermo.rv * (thermo.bolton_a * tc / denom - log_ev_ratio)
    )
    ds_dT = (thermo.cpd + r_vapor * thermo.cpv) / T + r_vapor * (
        thermo.rv * thermo.bolton_a * thermo.bolton_b / (denom * denom) - lv / (T * T)
    )
    return s_unsat, ds_dT
