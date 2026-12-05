"""Deprecated v1 compatibility shims backed by the v2 SI potential intensity engine.

All functions in this module emit :class:`DeprecationWarning` and accept the legacy
v1 mixed meteorological units (``degC``, ``hPa``, ``g/kg`` for :func:`pi`; ``K``,
``g/g``, ``hPa`` for :func:`cape`) alongside the historical v1 threshold defaults.
"""

from __future__ import annotations

import math
import warnings
from typing import Any

import numpy as np

from . import analyses, constants, utilities
from ._batch import KernelOptions, solve_pi_column
from .analyses import log_decompose_pi, pi_log_decomposition
from .constants import ThermoConstants, make_thermo_constants
from .parcel import lift_parcel_prepared, prepare_sounding
from .solvers import solve_saturated_temperature
from .status import CAPEStatus, PIStatus, map_status_to_legacy_ifl

__all__ = [
    "analyses",
    "cape",
    "log_decompose_pi",
    "pi",
    "pi_log_decomposition",
    "solve_temperature_from_entropy",
    "utilities",
]


def _current_legacy_thermo() -> ThermoConstants:
    return make_thermo_constants(
        cpd=constants.CPD,
        cpv=constants.CPV,
        cl=constants.CL,
        rd=constants.RD,
        rv=constants.RV,
        lv0=constants.ALV0,
    )


def solve_temperature_from_entropy(
    S: float,
    P: float,
    RP: float,
    T_initial: float,
) -> tuple[float, float, int]:
    """Deprecated v1 wrapper around :func:`tcpyPI.solvers.solve_saturated_temperature`.

    Accepts ``P`` in ``hPa`` and ``S`` using ``hPa`` dry-pressure reference, returning
    ``(TG, RG, IFLAG)`` with ``IFLAG in {1, 2}``.
    """
    warnings.warn(
        "solve_temperature_from_entropy() is deprecated since tcpyPI v2.0; "
        "use tcpyPI.solvers.solve_saturated_temperature() with SI units (Pa, K, kg/kg).",
        DeprecationWarning,
        stacklevel=2,
    )
    thermo = _current_legacy_thermo()
    p_pa = float(P) * 100.0
    s_si = float(S) - thermo.rd * math.log(100.0)
    tg, rg, ok = solve_saturated_temperature(
        s_target=s_si,
        p=p_pa,
        r_total=float(RP),
        t_guess=float(T_initial),
        thermo=thermo,
    )
    if not ok:
        return float(T_initial), float("nan"), 2
    return float(tg), float(rg), 1


def cape(
    TP: float,
    RP: float,
    PP: float,
    T: Any,
    R: Any,
    P: Any,
    ascent_flag: int = 0,
    ptop: float = 50.0,
    miss_handle: int = 1,
) -> tuple[float, float, float, int]:
    """Deprecated v1 ``cape(TP, RP, PP, T, R, P, ...)`` shim (``K``, ``g/g``, ``hPa``).

    Use :func:`tcpyPI.lift_parcel` with canonical SI units (``K``, ``kg/kg``, ``Pa``).
    """
    warnings.warn(
        "tcpyPI.cape() is deprecated since tcpyPI v2.0; use tcpyPI.lift_parcel() "
        "(SI units: K, Pa, kg/kg) instead.",
        DeprecationWarning,
        stacklevel=2,
    )
    thermo = _current_legacy_thermo()
    p_pa = np.ascontiguousarray(np.asarray(P, dtype=np.float64) * 100.0)
    t_k = np.ascontiguousarray(np.asarray(T, dtype=np.float64))
    r_kg = np.ascontiguousarray(np.asarray(R, dtype=np.float64))

    if p_pa.ndim != 1 or t_k.shape != p_pa.shape or r_kg.shape != p_pa.shape:
        raise ValueError("cape() expects matching 1D arrays for T, R, and P.")

    empty_log_p = np.empty(0, dtype=np.float64)
    env, prep_code = prepare_sounding(
        p_pa,
        t_k,
        r_kg,
        float(ptop) * 100.0,
        miss_handle == 0,
        True,
        thermo,
        empty_log_p,
        False,
    )
    if prep_code != 0:
        if prep_code == int(PIStatus.UNPHYSICAL_INPUT):
            return 0.0, float("nan"), float("nan"), 0
        return float("nan"), float("nan"), float("nan"), 3

    tp_f = float(TP)
    rp_f = float(RP)
    pp_pa = float(PP) * 100.0
    if rp_f < 1e-6 or tp_f < 200.0:
        return 0.0, float("nan"), float("nan"), 0

    ascent = lift_parcel_prepared(
        tp_f,
        rp_f,
        pp_pa,
        env,
        bool(ascent_flag == 1),
        thermo,
    )
    if ascent.status in (int(CAPEStatus.OK), int(CAPEStatus.TOP_TRUNCATED)):
        return float(ascent.cape), float(ascent.t_outflow), float(ascent.p_outflow) / 100.0, 1
    if ascent.status == int(CAPEStatus.NO_BUOYANCY):
        return 0.0, float("nan"), float("nan"), 4
    if ascent.status == int(CAPEStatus.MISSING_DATA):
        return float("nan"), float("nan"), float("nan"), 3
    if ascent.status == int(CAPEStatus.UNPHYSICAL_INPUT):
        return 0.0, float("nan"), float("nan"), 0
    return 0.0, float(env.T[0]), float(env.p[0]) / 100.0, 2


def pi(
    SSTC: float,
    MSL: float,
    P: Any,
    TC: Any,
    R: Any,
    CKCD: float = 0.9,
    ascent_flag: int = 0,
    diss_flag: int = 1,
    V_reduc: float = 0.8,
    ptop: float = 50.0,
    miss_handle: int = 1,
) -> tuple[float, float, int, float, float]:
    """Deprecated v1 ``pi(SSTC, MSL, P, TC, R, ...)`` shim (``degC``, ``hPa``, ``g/kg``).

    Preserves the historical v1 thresholds (``SST <= 5 °C -> NaN``, ``min(PM, 1000 hPa)``,
    ``PM < 400 hPa`` bailout, and zero-filling missing humidity strictly above launch)
    while solving parcel ascents and eyewall pressure with the full-precision v2 engine.
    Note one intentional v2 safety change: missing humidity at the lowest valid launch
    level (``R[first_valid]`` is ``NaN``) returns ``IFL = 3`` with ``NaN`` outputs rather
    than zero-filling the boundary-layer source.

    Use :func:`tcpyPI.potential_intensity` or :func:`tcpyPI.xarray.potential_intensity`
    for new code.
    """
    warnings.warn(
        "tcpyPI.pi() is deprecated since tcpyPI v2.0; use tcpyPI.potential_intensity() "
        "(SI units: K, Pa, kg/kg) or tcpyPI.xarray.potential_intensity() instead.",
        DeprecationWarning,
        stacklevel=2,
    )
    sstc_f = float(SSTC)
    if math.isnan(sstc_f) or sstc_f <= 5.0 or sstc_f > 100.0:
        return float("nan"), float("nan"), 0, float("nan"), float("nan")

    tc_arr = np.asarray(TC, dtype=np.float64)
    p_arr = np.asarray(P, dtype=np.float64)
    r_arr = np.asarray(R, dtype=np.float64)
    if p_arr.ndim != 1 or tc_arr.shape != p_arr.shape or r_arr.shape != p_arr.shape:
        raise ValueError("pi() expects matching 1D sounding arrays for P, TC, and R.")

    # Preserve v1 unit-band check on TC (returns IFL=0 when TC is in kelvin or <= -173.15 C).
    finite_tc = tc_arr[~np.isnan(tc_arr)]
    if finite_tc.size > 0 and (
        float(np.min(finite_tc + 273.15)) <= 100.0 or float(np.max(finite_tc)) > 100.0
    ):
        return float("nan"), float("nan"), 0, float("nan"), float("nan")

    thermo = _current_legacy_thermo()
    opts = KernelOptions(
        ck_cd=float(CKCD),
        pseudo_adiabatic=bool(ascent_flag == 1),
        dissipative_heating=bool(diss_flag == 1),
        v_reduc=float(V_reduc),
        eye_exponent=float(constants.b),
        ptop=float(ptop) * 100.0,
        sst_min=278.15,
        p_rmw_min=40_000.0,
        p_launch_cap=100_000.0,
        skip_subsurface_nans=bool(miss_handle == 0),
        zero_missing_upper_humidity=True,
        prefer_lower_equilibrium=False,
    )

    p_pa = np.ascontiguousarray(p_arr * 100.0, dtype=np.float64)
    t_k = np.ascontiguousarray(tc_arr + 273.15, dtype=np.float64)
    r_kg = np.ascontiguousarray(r_arr * 1e-3, dtype=np.float64)
    empty_log_p = np.empty(0, dtype=np.float64)

    sol = solve_pi_column(
        sstc_f + 273.15,
        float(MSL) * 100.0,
        p_pa,
        t_k,
        r_kg,
        opts,
        thermo,
        empty_log_p,
        False,
    )
    ifl = int(map_status_to_legacy_ifl(sol.status))
    return (
        float(sol.vmax),
        float(sol.pmin) / 100.0,
        ifl,
        float(sol.t_outflow),
        float(sol.p_outflow) / 100.0,
    )
