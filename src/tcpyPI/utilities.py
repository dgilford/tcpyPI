"""Helper and legacy v1 mixed-unit thermodynamic functions for tcpyPI.

For v2 SI-unit thermodynamic functions, see :mod:`tcpyPI.thermodynamics` and
:mod:`tcpyPI.diagnostics`.
"""
# doctest: +ELLIPSIS

from __future__ import annotations

from typing import Any

import numpy as np

from ._numba import njit
from .legacy import constants


def convert_lon_to180(lon360: Any) -> Any:
    """Convert longitudes from 0-360E to 180W-180E.

    Examples
    --------
    >>> convert_lon_to180(0)
    0
    >>> convert_lon_to180(180)
    180
    >>> convert_lon_to180(181)
    -179
    >>> convert_lon_to180(360)
    0
    """
    return -((-lon360 + 180) % 360 - 180)


def convert_lon_to360(lon180: Any) -> Any:
    """Convert longitudes from 180W-180E to 0-360E.

    Examples
    --------
    >>> convert_lon_to360(-1)
    359
    >>> convert_lon_to360(0)
    0
    >>> convert_lon_to360(1)
    1
    >>> convert_lon_to360(-180)
    180
    >>> convert_lon_to360(180)
    180
    """
    return lon180 % 360


@njit
def T_ktoC(Tk: float) -> float:
    """Convert kelvin to degrees Celsius.

    Examples
    --------
    >>> T_ktoC(273.15)
    0.0
    >>> T_ktoC(283.15)
    10.0
    """
    return Tk - 273.15


@njit
def T_Ctok(TC: float) -> float:
    """Convert degrees Celsius to kelvin.

    Examples
    --------
    >>> T_Ctok(0)
    273.15
    >>> T_Ctok(10)
    283.15
    """
    return TC + 273.15


@njit
def es_cc(TC: float) -> float:
    """Bolton (1980) saturation vapor pressure in ``hPa`` for ``TC`` in ``degC`` (legacy v1).

    Examples
    --------
    >>> es_cc(20)
    23.369...
    >>> es_cc(0)
    6.112...
    """
    return 6.112 * np.exp(17.67 * TC / (243.5 + TC))


@njit
def Lv(TC: float) -> float:
    """Latent heat of vaporization in ``J/kg`` for ``TC`` in ``degC`` (legacy v1).

    Examples
    --------
    >>> Lv(0)
    2501000.0
    >>> Lv(20)
    2488400.0
    """
    return constants.ALV0 + constants.CPVMCL * TC


@njit
def ev(R: float, P: float) -> float:
    """Water-vapor partial pressure in ``hPa`` from ``R`` (``g/g``) and ``P`` (``hPa``).

    Examples
    --------
    >>> ev(0.01, 1000)
    15.823...
    >>> ev(0.02, 1000)
    31.154...
    """
    return R * P / (constants.EPS + R)


@njit
def rv(E: float, P: float) -> float:
    """Water-vapor mixing ratio in ``g/g`` from ``E`` (``hPa``) and ``P`` (``hPa``).

    Examples
    --------
    >>> rv(15.942, 1000)
    0.010076...
    >>> rv(31.250, 1000)
    0.020063...
    """
    return constants.EPS * E / (P - E)


@njit
def entropy_S(T: float, R: float, P: float) -> float:
    """Legacy v1 total specific entropy (``T`` in ``K``, ``R`` in ``g/g``, ``P`` in ``hPa``).

    Examples
    --------
    >>> entropy_S(300, 0.01, 1000)
    3987.17...
    >>> entropy_S(290, 0.005, 900)
    3868.01...
    """
    if R <= 0.0:
        return constants.CPD * np.log(T) - constants.RD * np.log(P)
    ev_val = ev(R, P)
    es_val = es_cc(T - 273.15)
    rh = min(ev_val / es_val, 1.0)
    alv = Lv(T - 273.15)
    return (
        (constants.CPD + R * constants.CL) * np.log(T)
        - constants.RD * np.log(P - ev_val)
        + alv * R / T
        - R * constants.RV * np.log(rh)
    )


@njit
def Trho(T: float, RT: float, R: float) -> float:
    """Density temperature (``K``) from ``T`` (``K``), total ``RT`` and vapor ``R`` (``g/g``).

    Examples
    --------
    >>> Trho(300, 0.02, 0.01)
    298.84...
    >>> Trho(290, 0.01, 0.005)
    289.43...
    """
    return T * (1.0 + R / constants.EPS) / (1.0 + RT)


@njit
def e_pLCL(TP: float, RH: float, PP: float) -> float:
    """Empirical lifting condensation level pressure in ``hPa`` (legacy v1 helper).

    Examples
    --------
    >>> e_pLCL(300, 0.8, 1000)
    948.70...
    >>> e_pLCL(290, 0.7, 900)
    830.83...
    """
    return PP * (RH ** (TP / (constants.A - constants.B * RH - TP)))


@njit
def pi_efficiency(sstk: float, t0: float) -> float:
    """Tropical cyclone Carnot efficiency ``(sstk - t0) / t0`` (both in ``K``).

    Examples
    --------
    >>> pi_efficiency(300, 200)
    0.5
    >>> pi_efficiency(295, 210)
    0.404...
    """
    return (sstk - t0) / t0


@njit
def pi_diseq_resid(pi: float, sstk: float, t0: float, CKCD: float = 0.9) -> float:
    """Thermodynamic disequilibrium residual ``pi**2 / (CKCD * efficiency)`` in ``J/kg``.

    Examples
    --------
    >>> pi_diseq_resid(70, 300, 200, 0.9)
    10888.88...
    >>> pi_diseq_resid(50, 295, 210, 0.9)
    6862.74...
    """
    eff = (sstk - t0) / t0
    return (pi * pi) / (CKCD * eff)


@njit
def decompose_pi(
    pi: float, sstk: float, t0: float, CKCD: float = 0.9
) -> tuple[float, float, float, float]:
    """Scalar Wing et al. (2015, Eq. 2) log decomposition ``(lnpi, lneff, lndiseq, lnCKCD)``.

    Examples
    --------
    >>> decompose_pi(70, 300, 200, 0.9)
    (8.496..., -0.693..., 9.295..., -0.105...)
    >>> decompose_pi(50, 295, 210, 0.9)
    (7.824..., -0.904..., 8.833..., -0.105...)
    >>> decompose_pi(70, 300, 300, 0.9)
    (nan, nan, nan, -0.105...)
    >>> decompose_pi(0, 300, 200, 0.9)
    (nan, -0.693..., nan, -0.105...)
    """
    ln_ckcd = np.log(CKCD)
    eff = (sstk - t0) / t0
    if eff > 0.0:
        lneff = np.log(eff)
        if pi > 0.0:
            lnpi = 2.0 * np.log(pi)
            lndiseq = lnpi - lneff - ln_ckcd
            return lnpi, lneff, lndiseq, ln_ckcd
        return np.nan, lneff, np.nan, ln_ckcd
    return np.nan, np.nan, np.nan, ln_ckcd
