"""Thermodynamic constants and presets for tropical cyclone potential intensity.

All internal v2 calculations use strict SI units:
- Specific heats and gas constants: J / (kg * K)
- Latent heat of vaporization: J / kg
- Temperature: K
- Pressure: Pa
- Mixing ratio and specific humidity: kg / kg
"""

from __future__ import annotations

from typing import NamedTuple


class ThermoConstants(NamedTuple):
    """Immutable SI thermodynamic constants passed explicitly into compiled kernels.

    Attributes
    ----------
    cpd : float
        Specific heat of dry air at constant pressure (J / (kg * K)).
    cpv : float
        Specific heat of water vapor at constant pressure (J / (kg * K)).
    cl : float
        Specific heat of liquid water (J / (kg * K)).
    rd : float
        Gas constant for dry air (J / (kg * K)).
    rv : float
        Gas constant for water vapor (J / (kg * K)).
    lv0 : float
        Latent heat of vaporization at ``t_freeze`` (J / kg).
    eps : float
        Ratio of gas constants ``rd / rv`` (dimensionless).
    cpvmcl : float
        Difference ``cpv - cl`` entering ``Lv(T)`` (J / (kg * K)).
    t_freeze : float
        Freezing point reference temperature (K), 273.15 K.
    es0 : float
        Bolton (1980) saturation vapor pressure at ``t_freeze`` (Pa), 611.2 Pa.
    bolton_a : float
        Bolton (1980) Magnus numerator coefficient (dimensionless), 17.67.
    bolton_b : float
        Bolton (1980) Magnus denominator offset (K), 243.5 K.
    """

    cpd: float
    cpv: float
    cl: float
    rd: float
    rv: float
    lv0: float
    eps: float
    cpvmcl: float
    t_freeze: float
    es0: float
    bolton_a: float
    bolton_b: float


def make_thermo_constants(
    *,
    cpd: float = 1005.7,
    cpv: float = 1870.0,
    cl: float = 2500.0,
    rd: float = 287.04,
    rv: float = 461.5,
    lv0: float = 2.501e6,
    t_freeze: float = 273.15,
    es0: float = 611.2,
    bolton_a: float = 17.67,
    bolton_b: float = 243.5,
) -> ThermoConstants:
    """Construct a self-consistent :class:`ThermoConstants` tuple with derived fields."""
    return ThermoConstants(
        cpd=float(cpd),
        cpv=float(cpv),
        cl=float(cl),
        rd=float(rd),
        rv=float(rv),
        lv0=float(lv0),
        eps=float(rd) / float(rv),
        cpvmcl=float(cpv) - float(cl),
        t_freeze=float(t_freeze),
        es0=float(es0),
        bolton_a=float(bolton_a),
        bolton_b=float(bolton_b),
    )


# Specific heat of liquid water, cl = 2500.0 J/(kg*K): deliberately set below its
# physical value (~4190 J/(kg*K)) in EMANUEL_THERMO to match Emanuel's pcmin and
# CONVECT v4.3c (2002), where cl was tuned to reduce an upper-tropospheric warm bias
# of lifted parcels against TOGA COARE IFA soundings. With cl = 4190.0 (PHYSICAL_THERMO),
# reversible VMAX over warm tropical oceans rises by ~2 m/s (~3%) and PMIN drops by ~7 hPa.
# References:
#   https://texmex.mit.edu/pub/emanuel/CONVECT4/convect_history.pdf (v4.3c entry)
#   https://texmex.mit.edu/pub/emanuel/CONVECT4/reference.pdf (section A)
EMANUEL_THERMO: ThermoConstants = make_thermo_constants(cl=2500.0)
PHYSICAL_THERMO: ThermoConstants = make_thermo_constants(cl=4190.0)


# Legacy module-level constants retained for v1 backward compatibility.
CPD: float = EMANUEL_THERMO.cpd
CPV: float = EMANUEL_THERMO.cpv
CL: float = EMANUEL_THERMO.cl
CPVMCL: float = EMANUEL_THERMO.cpvmcl
RV: float = EMANUEL_THERMO.rv
RD: float = EMANUEL_THERMO.rd
EPS: float = EMANUEL_THERMO.eps
ALV0: float = EMANUEL_THERMO.lv0
A: float = 1669.0
B: float = 122.0
b: float = 2.0
ptop: float = 50.0
