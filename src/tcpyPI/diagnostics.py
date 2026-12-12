"""Vectorized SI potential intensity diagnostics and Wing et al. (2015) log decomposition."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from .units import as_float_array, unwrap_pint_inputs, validate_si_plausibility


@dataclass(frozen=True, slots=True)
class LogDecomposition:
    """Wing et al. (2015, Eq. 2) decomposition ``ln(vmax**2) = ln_eff + ln_diseq + ln_ck_cd``."""

    ln_vmax2: Any
    ln_eff: Any
    ln_diseq: Any
    ln_ck_cd: float


def _efficiency_si(
    sst_arr: np.ndarray, t0_arr: np.ndarray, *, dissipative_heating: bool = True
) -> np.ndarray:
    """Compute Carnot efficiency on pre-validated float64 SI arrays (K)."""
    denom = t0_arr if dissipative_heating else sst_arr
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(denom > 0.0, (sst_arr - t0_arr) / denom, np.nan)


def _disequilibrium_si(wind: np.ndarray, eff: np.ndarray, ck_cd: float) -> np.ndarray:
    """BE98 disequilibrium (J/kg) using the same efficiency as the log terms."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(eff > 0.0, (wind * wind) / (ck_cd * eff), np.nan)


def _log_decomposition_si(wind: np.ndarray, eff: np.ndarray, ck_cd: float) -> LogDecomposition:
    """Wing et al. (2015) log terms, with a separate validity mask for zero wind."""
    ln_ck_cd = float(np.log(ck_cd))
    with np.errstate(divide="ignore", invalid="ignore"):
        valid_eff = eff > 0.0
        valid_v = valid_eff & (wind > 0.0)
        ln_eff = np.where(valid_eff, np.log(eff), np.nan)
        ln_vmax2 = np.where(valid_v, 2.0 * np.log(wind), np.nan)
        ln_diseq = np.where(valid_v, ln_vmax2 - ln_eff - ln_ck_cd, np.nan)
    if wind.ndim == 0:
        return LogDecomposition(float(ln_vmax2), float(ln_eff), float(ln_diseq), ln_ck_cd)
    return LogDecomposition(ln_vmax2, ln_eff, ln_diseq, ln_ck_cd)


def efficiency(sst: Any, t_outflow: Any, *, dissipative_heating: bool = True) -> Any:
    """Compute tropical cyclone Carnot efficiency from SI ``sst`` (K) and ``t_outflow`` (K).

    With ``dissipative_heating=True`` (Bister & Emanuel 1998; Wing et al. 2015), returns
    ``(sst - t_outflow) / t_outflow``; with ``False``, returns ``(sst - t_outflow) / sst``.
    """
    mags, registry = unwrap_pint_inputs([("sst", sst, "K"), ("t_outflow", t_outflow, "K")])
    sst_arr, t0_arr = map(as_float_array, mags)
    if registry is None:
        validate_si_plausibility(
            temperatures=[("sst", sst_arr), ("t_outflow", t0_arr)],
            caller="efficiency()",
        )

    eff = _efficiency_si(sst_arr, t0_arr, dissipative_heating=dissipative_heating)
    out: Any = float(eff) if eff.ndim == 0 else eff
    if registry is not None:
        return registry.Quantity(out, "dimensionless")
    return out


def _wind_inputs(
    vmax: Any, sst: Any, t_outflow: Any, ck_cd: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray, Any]:
    """Convert the three wind-diagnostic inputs to SI, preserving masks and registry."""
    if ck_cd <= 0.0:
        raise ValueError(f"ck_cd must be positive, got {ck_cd!r}.")
    magnitudes, registry = unwrap_pint_inputs(
        [("vmax", vmax, "m / s"), ("sst", sst, "K"), ("t_outflow", t_outflow, "K")]
    )
    wind, surface, outflow = map(as_float_array, magnitudes)
    return wind, surface, outflow, registry


def disequilibrium(
    vmax: Any,
    sst: Any,
    t_outflow: Any,
    *,
    ck_cd: float = 0.9,
    dissipative_heating: bool = True,
) -> Any:
    """Compute thermodynamic disequilibrium (J/kg) as the BE98 Eq. 21 residual.

    Returns ``vmax**2 / (ck_cd * efficiency)`` where ``efficiency > 0``, else ``NaN``.
    """
    v_arr, sst_arr, t0_arr, registry = _wind_inputs(vmax, sst, t_outflow, ck_cd)
    if registry is None:
        validate_si_plausibility(
            temperatures=[("sst", sst_arr), ("t_outflow", t0_arr)],
            caller="disequilibrium()",
        )

    eff = _efficiency_si(sst_arr, t0_arr, dissipative_heating=dissipative_heating)
    diseq = _disequilibrium_si(v_arr, eff, ck_cd)
    out: Any = float(diseq) if diseq.ndim == 0 else diseq
    if registry is not None:
        return registry.Quantity(out, "J / kg")
    return out


def log_decomposition(
    vmax: Any,
    sst: Any,
    t_outflow: Any,
    *,
    ck_cd: float = 0.9,
    dissipative_heating: bool = True,
) -> LogDecomposition:
    """Decompose ``ln(vmax**2)`` into efficiency, disequilibrium, and ``ln(ck_cd)`` terms.

    Follows Wing et al. (2015, Eq. 2) in SI units (``vmax`` in ``m/s``, ``sst`` and
    ``t_outflow`` in ``K``):
    - When ``efficiency <= 0`` (including shallow near-surface plumes where virtual-temperature
      moisture buoyancy gives ``vmax > 0`` while ``t_outflow >= sst``): ``ln_vmax2``, ``ln_eff``,
      and ``ln_diseq`` are ``NaN``.
    - When ``efficiency > 0`` and ``vmax <= 0``: ``ln_eff`` is finite; ``ln_vmax2`` and
      ``ln_diseq`` are ``NaN``.
    """
    wind, surface, outflow, registry = _wind_inputs(vmax, sst, t_outflow, ck_cd)
    v_arr, sst_arr, t0_arr = np.broadcast_arrays(wind, surface, outflow)
    if registry is None:
        validate_si_plausibility(
            temperatures=[("sst", sst_arr), ("t_outflow", t0_arr)],
            caller="log_decomposition()",
        )

    eff = _efficiency_si(sst_arr, t0_arr, dissipative_heating=dissipative_heating)
    return _log_decomposition_si(v_arr, eff, ck_cd)
