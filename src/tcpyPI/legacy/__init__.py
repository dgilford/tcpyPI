"""Deprecated v1 compatibility shims backed by the v2 SI potential intensity engine.

All functions in this package emit :class:`DeprecationWarning` and accept the legacy
v1 mixed meteorological units (``degC``, ``hPa``, ``g/kg`` for :func:`pi`; ``K``,
``g/g``, ``hPa`` for :func:`cape`) alongside the historical v1 threshold defaults.
"""

from __future__ import annotations

import importlib
import math
import warnings
from typing import Any

import numpy as np

from .._batch import solve_pi_column
from .._column import KernelOptions
from ..analyses import log_decompose_pi, pi_log_decomposition
from ..constants import ThermoConstants, make_thermo_constants
from ..parcel import _has_unphysical_supersaturation, lift_parcel_prepared, prepare_sounding
from ..solvers import solve_saturated_temperature
from ..status import ParcelStatus, PotentialIntensityStatus, map_status_to_legacy_ifl
from ..thermodynamics import vapor_pressure
from ..units import as_float_array
from . import constants

__all__ = [
    "analyses",
    "cape",
    "constants",
    "log_decompose_pi",
    "pi",
    "pi_log_decomposition",
    "solve_temperature_from_entropy",
    "utilities",
]


def __getattr__(name: str) -> Any:
    # Resolved on first use: tcpyPI.utilities imports this package for its constants.
    if name in ("analyses", "utilities"):
        return importlib.import_module(f"..{name}", __name__)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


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

    Notes
    -----
    Intentional difference from v1.5 / #107:
    - Launch parcels with ``RP >= 1`` or gross unphysical supersaturation (``e_v > 2 * e_s(TP)``
      and ``RP - r_s(TP, PP) > 5e-4 kg/kg``, such as ``g/kg`` passed as ``g/g``) return
      ``(0.0, nan, nan, 0)`` (``IFLAG = 0``), matching :func:`tcpyPI.lift_parcel`'s
      ``UNPHYSICAL_INPUT`` screen rather than integrating unphysical CAPE.
    """
    warnings.warn(
        "tcpyPI.cape() is deprecated since tcpyPI v2.0; use tcpyPI.lift_parcel() "
        "(SI units: K, Pa, kg/kg) instead.",
        DeprecationWarning,
        stacklevel=2,
    )
    thermo = _current_legacy_thermo()
    p_pa = np.ascontiguousarray(as_float_array(P) * 100.0)
    t_k = np.ascontiguousarray(as_float_array(T))
    r_kg = np.ascontiguousarray(as_float_array(R))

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
        if prep_code == int(PotentialIntensityStatus.UNPHYSICAL_INPUT):
            return 0.0, float("nan"), float("nan"), 0
        return float("nan"), float("nan"), float("nan"), 3

    tp_f = float(as_float_array(TP))
    rp_f = float(as_float_array(RP))
    pp_pa = float(as_float_array(PP)) * 100.0
    if math.isnan(tp_f) or math.isnan(rp_f) or math.isnan(pp_pa):
        return float("nan"), float("nan"), float("nan"), 3
    if (
        not (math.isfinite(tp_f) and math.isfinite(rp_f) and math.isfinite(pp_pa))
        or rp_f < 1e-6
        or rp_f >= 1.0
        or tp_f < 200.0
        or tp_f >= 400.0
        or pp_pa <= 0.0
    ):
        return 0.0, float("nan"), float("nan"), 0
    ev_pub = vapor_pressure(rp_f, pp_pa, thermo)
    if ev_pub >= pp_pa or _has_unphysical_supersaturation(tp_f, rp_f, pp_pa, ev_pub, thermo):
        return 0.0, float("nan"), float("nan"), 0

    ascent = lift_parcel_prepared(
        tp_f,
        rp_f,
        pp_pa,
        env,
        bool(ascent_flag == 1),
        thermo,
    )
    if ascent.status in (int(ParcelStatus.OK), int(ParcelStatus.TOP_TRUNCATED)):
        return float(ascent.cape), float(ascent.t_outflow), float(ascent.p_outflow) / 100.0, 1
    if ascent.status == int(ParcelStatus.NO_BUOYANCY):
        return 0.0, float("nan"), float("nan"), 4
    if ascent.status == int(ParcelStatus.MISSING_DATA):
        return float("nan"), float("nan"), float("nan"), 3
    if ascent.status == int(ParcelStatus.UNPHYSICAL_INPUT):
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
    Note five intentional v2 safety and continuity refinements over v1 / ``#107``:

    1. Missing humidity at the lowest valid launch level (``R[first_valid]`` is ``NaN``)
       returns ``IFL = 3`` with ``NaN`` outputs rather than zero-filling surface air.
    2. Levels strictly above ``ptop`` (``P < ptop``) are discarded before checking ``TC``
       for ``NaN``, so missing temperatures above ``ptop`` no longer trigger ``IFL = 3``
       when ``miss_handle = 1``.
    3. When ``miss_handle = 0`` and leading subsurface levels are ``NaN``, the ambient
       parcel launches from ``first_valid`` (returning ``IFL = 1`` with finite ``PMIN``)
       rather than array index ``0`` (``IFL = 0`` with ``PMIN = NaN`` in ``#107``).
    4. Negative mixing ratios (``R < 0`` at ``P >= ptop``, such as unclipped spectral
       ringing) return ``IFL = 0`` with ``NaN`` outputs rather than passing negative
       vapor pressures into parcel thermodynamics.
    5. Supersaturated boundary-parcel launch states (``e_v(R[0], MSL) > e_s(T[0])``)
       equilibrate isentropically at launch so CAPE remains continuous across sounding
       levels (shifting 4 near-saturated warm-ocean sample columns by ``<= 0.004 m/s``).

    Use :func:`tcpyPI.potential_intensity` or :func:`tcpyPI.xarray.potential_intensity`
    for new code.
    """
    warnings.warn(
        "tcpyPI.pi() is deprecated since tcpyPI v2.0; use tcpyPI.potential_intensity() "
        "(SI units: K, Pa, kg/kg) or tcpyPI.xarray.potential_intensity() instead.",
        DeprecationWarning,
        stacklevel=2,
    )
    sstc_f = float(as_float_array(SSTC))
    if math.isnan(sstc_f) or sstc_f <= 5.0 or sstc_f > 100.0:
        return float("nan"), float("nan"), 0, float("nan"), float("nan")

    tc_arr = as_float_array(TC)
    p_arr = as_float_array(P)
    r_arr = as_float_array(R)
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
        wind_reduction=float(V_reduc),
        eye_exponent=float(constants.b),
        p_top=float(ptop) * 100.0,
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
        float(as_float_array(MSL)) * 100.0,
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
