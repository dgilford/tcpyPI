"""Legacy v1 analysis helpers (deprecated in favor of ``tcpyPI.diagnostics``)."""

from __future__ import annotations

import warnings
from typing import Any

import numpy as np

from .diagnostics import log_decomposition


def _maybe_scalar(value: np.ndarray | float) -> Any:
    return float(value) if np.ndim(value) == 0 else value


def _sst_to_kelvin(sst: Any, sst_units: str) -> np.ndarray:
    units = sst_units.upper()
    if units == "K":
        return np.asarray(sst, dtype=np.float64)
    if units == "C":
        return np.asarray(sst, dtype=np.float64) + 273.15
    raise ValueError(f"Unsupported sst_units={sst_units!r}; expected 'C' or 'K'.")


def log_decompose_pi(
    pi: Any,
    sst: Any,
    t0: Any,
    CKCD: float = 0.9,
    *,
    sst_units: str = "K",
) -> tuple[Any, Any, Any, float]:
    """Deprecated v1 wrapper for Wing et al. (2015) logarithmic PI decomposition.

    Use :func:`tcpyPI.diagnostics.log_decomposition` with SI units instead.
    """
    warnings.warn(
        "log_decompose_pi() is deprecated since tcpyPI v2.0; "
        "use tcpyPI.log_decomposition() (SI units) instead.",
        DeprecationWarning,
        stacklevel=2,
    )
    sst_k = _sst_to_kelvin(sst, sst_units)
    pi_arr = np.asarray(pi, dtype=np.float64)
    t0_arr = np.asarray(t0, dtype=np.float64)

    is_scalar = pi_arr.ndim == 0 and np.ndim(sst) == 0 and t0_arr.ndim == 0
    dec = log_decomposition(pi_arr, sst_k, t0_arr, ck_cd=float(CKCD))
    if is_scalar:
        return (
            _maybe_scalar(dec.ln_vmax2),
            _maybe_scalar(dec.ln_eff),
            _maybe_scalar(dec.ln_diseq),
            dec.ln_ck_cd,
        )
    return dec.ln_vmax2, dec.ln_eff, dec.ln_diseq, dec.ln_ck_cd


def pi_log_decomposition(
    SSTC: Any,
    MSL: Any,
    P: Any,
    TC: Any,
    R: Any,
    CKCD: float = 0.9,
    *,
    ascent_flag: int = 0,
    diss_flag: int = 1,
    V_reduc: float = 0.8,
    ptop: float = 50.0,
    miss_handle: int = 1,
) -> dict[str, Any]:
    """Deprecated v1 convenience wrapper running ``pi()`` and ``log_decompose_pi()``.

    Use ``tcpyPI.potential_intensity(..., diagnostics=True)`` instead.
    """
    warnings.warn(
        "pi_log_decomposition() is deprecated since tcpyPI v2.0; "
        "use tcpyPI.potential_intensity(..., diagnostics=True) instead.",
        DeprecationWarning,
        stacklevel=2,
    )
    from .legacy import pi as _legacy_pi

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        vmax, pmin, ifl, t0, otl = _legacy_pi(
            SSTC,
            MSL,
            P,
            TC,
            R,
            CKCD=CKCD,
            ascent_flag=ascent_flag,
            diss_flag=diss_flag,
            V_reduc=V_reduc,
            ptop=ptop,
            miss_handle=miss_handle,
        )
        lnpi, lneff, lndiseq, ln_ckcd = log_decompose_pi(
            vmax,
            SSTC,
            t0,
            CKCD=CKCD,
            sst_units="C",
        )

    return {
        "vmax": vmax,
        "pmin": pmin,
        "ifl": ifl,
        "t0": t0,
        "otl": otl,
        "lnpi": lnpi,
        "lneff": lneff,
        "lndiseq": lndiseq,
        "lnCKCD": ln_ckcd,
    }
