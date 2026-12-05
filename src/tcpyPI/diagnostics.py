"""Vectorized SI potential intensity diagnostics and Wing et al. (2015) log decomposition."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from .units import unwrap_pint_inputs, validate_si_plausibility


@dataclass(frozen=True, slots=True)
class LogDecomposition:
    """Wing et al. (2015, Eq. 2) decomposition ``ln(V_max^2) = ln_eff + ln_diseq + ln_ck_cd``."""

    ln_pi: Any
    ln_eff: Any
    ln_diseq: Any
    ln_ck_cd: float


def efficiency(sst: Any, t_outflow: Any, *, dissipative_heating: bool = True) -> Any:
    """Compute tropical cyclone Carnot efficiency from SI ``sst`` (K) and ``t_outflow`` (K).

    With ``dissipative_heating=True`` (Bister & Emanuel 1998; Wing et al. 2015), returns
    ``(sst - t_outflow) / t_outflow``; with ``False``, returns ``(sst - t_outflow) / sst``.
    """
    mags, registry = unwrap_pint_inputs([("sst", sst, "K"), ("t_outflow", t_outflow, "K")])
    sst_raw, t0_raw = mags
    is_scalar = np.ndim(sst_raw) == 0 and np.ndim(t0_raw) == 0
    sst_arr = np.asarray(sst_raw, dtype=np.float64)
    t0_arr = np.asarray(t0_raw, dtype=np.float64)
    if registry is None:
        validate_si_plausibility(
            temperatures=[("sst", sst_arr), ("t_outflow", t0_arr)],
            caller="efficiency()",
        )

    denom = t0_arr if dissipative_heating else sst_arr
    with np.errstate(divide="ignore", invalid="ignore"):
        eff = np.where(denom > 0.0, (sst_arr - t0_arr) / denom, np.nan)

    out: Any = float(eff) if is_scalar else eff
    if registry is not None:
        return registry.Quantity(out, "dimensionless")
    return out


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
    if ck_cd <= 0.0:
        raise ValueError(f"ck_cd must be positive, got {ck_cd!r}.")

    mags, registry = unwrap_pint_inputs(
        [
            ("vmax", vmax, "m / s"),
            ("sst", sst, "K"),
            ("t_outflow", t_outflow, "K"),
        ]
    )
    v_raw, sst_raw, t0_raw = mags
    is_scalar = np.ndim(v_raw) == 0 and np.ndim(sst_raw) == 0 and np.ndim(t0_raw) == 0
    v_arr = np.asarray(v_raw, dtype=np.float64)
    sst_arr = np.asarray(sst_raw, dtype=np.float64)
    t0_arr = np.asarray(t0_raw, dtype=np.float64)
    if registry is None:
        validate_si_plausibility(
            temperatures=[("sst", sst_arr), ("t_outflow", t0_arr)],
            caller="disequilibrium()",
        )

    denom = t0_arr if dissipative_heating else sst_arr
    with np.errstate(divide="ignore", invalid="ignore"):
        eff = np.where(denom > 0.0, (sst_arr - t0_arr) / denom, np.nan)
        diseq = np.where(eff > 0.0, (v_arr * v_arr) / (ck_cd * eff), np.nan)

    out: Any = float(diseq) if is_scalar else diseq
    if registry is not None:
        return registry.Quantity(out, "J / kg")
    return out


def decompose_pi_log(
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
    - When ``efficiency <= 0``: ``ln_pi``, ``ln_eff``, and ``ln_diseq`` are ``NaN``.
    - When ``efficiency > 0`` and ``vmax <= 0``: ``ln_eff`` is finite; ``ln_pi`` and
      ``ln_diseq`` are ``NaN``.
    """
    if ck_cd <= 0.0:
        raise ValueError(f"ck_cd must be positive, got {ck_cd!r}.")

    mags, registry = unwrap_pint_inputs(
        [
            ("vmax", vmax, "m / s"),
            ("sst", sst, "K"),
            ("t_outflow", t_outflow, "K"),
        ]
    )
    v_raw, sst_raw, t0_raw = mags
    is_scalar = np.ndim(v_raw) == 0 and np.ndim(sst_raw) == 0 and np.ndim(t0_raw) == 0
    v_arr, sst_arr, t0_arr = np.broadcast_arrays(
        np.asarray(v_raw, dtype=np.float64),
        np.asarray(sst_raw, dtype=np.float64),
        np.asarray(t0_raw, dtype=np.float64),
    )
    if registry is None:
        validate_si_plausibility(
            temperatures=[("sst", sst_arr), ("t_outflow", t0_arr)],
            caller="decompose_pi_log()",
        )

    ln_ck_cd = float(np.log(ck_cd))
    denom = t0_arr if dissipative_heating else sst_arr
    with np.errstate(divide="ignore", invalid="ignore"):
        eff = np.where(denom > 0.0, (sst_arr - t0_arr) / denom, np.nan)
        valid_eff = eff > 0.0
        valid_v = valid_eff & (v_arr > 0.0)
        ln_eff = np.where(valid_eff, np.log(eff), np.nan)
        ln_pi = np.where(valid_v, 2.0 * np.log(v_arr), np.nan)
        ln_diseq = np.where(valid_v, ln_pi - ln_eff - ln_ck_cd, np.nan)

    if is_scalar:
        return LogDecomposition(
            ln_pi=float(ln_pi),
            ln_eff=float(ln_eff),
            ln_diseq=float(ln_diseq),
            ln_ck_cd=ln_ck_cd,
        )
    return LogDecomposition(
        ln_pi=ln_pi,
        ln_eff=ln_eff,
        ln_diseq=ln_diseq,
        ln_ck_cd=ln_ck_cd,
    )
