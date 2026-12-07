"""Primary SI potential intensity API (Bister & Emanuel 2002) for tcpyPI v2."""

from __future__ import annotations

import math
import threading
from dataclasses import dataclass
from typing import Any, Literal

import numpy as np

from ._batch import KernelOptions, solve_pi_batch_parallel, solve_pi_batch_serial
from .constants import EMANUEL_THERMO, ThermoConstants
from .diagnostics import _disequilibrium_si, _efficiency_si, _log_decomposition_si
from .status import VALID_STATUS_MAX, PotentialIntensityStatus, summarize_status_counts
from .units import (
    unwrap_pint_inputs,
    unwrap_pint_scalar_or_none,
    validate_si_plausibility,
)

__all__ = [
    "PotentialIntensityDiagnostics",
    "PotentialIntensityOptions",
    "PotentialIntensityResult",
    "potential_intensity",
]


@dataclass(frozen=True, slots=True)
class PotentialIntensityOptions:
    """Configuration options for :func:`potential_intensity` (all dimensional fields in SI).

    Attributes
    ----------
    ck_cd : float, default=0.9
        Ratio of enthalpy to momentum surface exchange coefficients ``C_k / C_D``.
    pseudo_adiabatic : bool, default=False
        ``False`` for reversible moist ascent (retaining condensate loading);
        ``True`` for pseudo-adiabatic ascent.
    dissipative_heating : bool, default=True
        Include surface dissipative heating factor ``SST / T_outflow`` when ``True``.
    wind_reduction : float, default=0.8
        Reduction factor from gradient wind speed to 10 m wind speed.
    eye_exponent : float, default=2.0
        Exponent ``b`` governing eye-wall to storm-center pressure fall (BE02 Eq. 4).
    p_top : float, default=5000.0
        Inclusive upper-level pressure bound in ``Pa`` (``5000.0 Pa == 50 hPa``).
    sst_min : float | None, default=None
        Optional minimum SST threshold in ``K`` (e.g. ``278.15`` for ``5 °C``); columns
        with ``sst <= sst_min`` receive :attr:`PotentialIntensityStatus.COLD_SST`. ``None``
        disables any arbitrary SST cutoff (scientific choice A1).
    p_rmw_min : float | None, default=None
        Optional lower bound on eyewall pressure in ``Pa`` (e.g. ``40_000.0`` for ``400 hPa``);
        ``None`` uses natural mathematical hypercane turnover detection (choice C1).
    subsurface_nans : {"reject", "skip"}, default="reject"
        How to treat leading ``NaN`` sounding levels at high pressure (below terrain).
    missing_upper_humidity : {"reject", "zero"}, default="reject"
        How to treat ``NaN`` humidity values strictly above the launch level (choice D1).
    equilibrium : {"upper", "lower"}, default="upper"
        Which stable eyewall equilibrium to report when deeper-regime probing detects
        multiple locally stable fixed-point equilibria
        (:attr:`PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA`):
        ``"upper"`` selects the highest-pressure (spontaneous ambient spin-up) equilibrium;
        ``"lower"`` searches for a lower-pressure stable (finite-amplitude deep hurricane)
        equilibrium down to the vapor/sounding floor.
    """

    ck_cd: float = 0.9
    pseudo_adiabatic: bool = False
    dissipative_heating: bool = True
    wind_reduction: float = 0.8
    eye_exponent: float = 2.0
    p_top: float = 5000.0
    sst_min: float | None = None
    p_rmw_min: float | None = None
    subsurface_nans: Literal["reject", "skip"] = "reject"
    missing_upper_humidity: Literal["reject", "zero"] = "reject"
    equilibrium: Literal["upper", "lower"] = "upper"

    def __post_init__(self) -> None:
        p_top_si = unwrap_pint_scalar_or_none(self.p_top, "Pa", "p_top")
        sst_min_si = unwrap_pint_scalar_or_none(self.sst_min, "K", "sst_min")
        prmw_min_si = unwrap_pint_scalar_or_none(self.p_rmw_min, "Pa", "p_rmw_min")
        object.__setattr__(self, "p_top", float(0.0 if p_top_si is None else p_top_si))
        object.__setattr__(self, "sst_min", sst_min_si)
        object.__setattr__(self, "p_rmw_min", prmw_min_si)

        if self.ck_cd <= 0.0 or not math.isfinite(self.ck_cd):
            raise ValueError(f"ck_cd must be finite and > 0, got {self.ck_cd!r}.")
        if self.wind_reduction <= 0.0 or not math.isfinite(self.wind_reduction):
            raise ValueError(f"wind_reduction must be finite and > 0, got {self.wind_reduction!r}.")
        if self.eye_exponent <= 0.0 or not math.isfinite(self.eye_exponent):
            raise ValueError(f"eye_exponent must be finite and > 0, got {self.eye_exponent!r}.")
        if self.p_top < 0.0 or not math.isfinite(self.p_top):
            raise ValueError(f"p_top must be finite and >= 0 Pa, got {self.p_top!r}.")
        if self.sst_min is not None and not math.isfinite(self.sst_min):
            raise ValueError(f"sst_min must be finite or None, got {self.sst_min!r}.")
        if self.p_rmw_min is not None and (
            self.p_rmw_min < 0.0 or not math.isfinite(self.p_rmw_min)
        ):
            raise ValueError(f"p_rmw_min must be >= 0 Pa or None, got {self.p_rmw_min!r}.")
        if self.subsurface_nans not in ("reject", "skip"):
            raise ValueError(
                f"subsurface_nans must be 'reject' or 'skip', got {self.subsurface_nans!r}."
            )
        if self.missing_upper_humidity not in ("reject", "zero"):
            raise ValueError(
                "missing_upper_humidity must be 'reject' or 'zero', "
                f"got {self.missing_upper_humidity!r}."
            )
        if self.equilibrium not in ("upper", "lower"):
            raise ValueError(f"equilibrium must be 'upper' or 'lower', got {self.equilibrium!r}.")

    def _to_kernel_options(self, *, p_launch_cap: float = math.inf) -> KernelOptions:
        return KernelOptions(
            ck_cd=float(self.ck_cd),
            pseudo_adiabatic=bool(self.pseudo_adiabatic),
            dissipative_heating=bool(self.dissipative_heating),
            wind_reduction=float(self.wind_reduction),
            eye_exponent=float(self.eye_exponent),
            p_top=float(self.p_top),
            sst_min=math.nan if self.sst_min is None else float(self.sst_min),
            p_rmw_min=0.0 if self.p_rmw_min is None else float(self.p_rmw_min),
            p_launch_cap=float(p_launch_cap),
            skip_subsurface_nans=(self.subsurface_nans == "skip"),
            zero_missing_upper_humidity=(self.missing_upper_humidity == "zero"),
            prefer_lower_equilibrium=(self.equilibrium == "lower"),
        )


@dataclass(frozen=True, slots=True)
class PotentialIntensityDiagnostics:
    """Intermediate physical states, Wing et al. (2015) decomposition, and solver metrics."""

    p_rmw: Any
    cape_star: Any
    cape_boundary: Any
    cape_ambient: Any
    efficiency: Any
    disequilibrium: Any
    ln_vmax2: Any
    ln_eff: Any
    ln_diseq: Any
    ln_ck_cd: float
    residual: Any
    evaluations: Any
    multiple_equilibria: Any = False


@dataclass(frozen=True, slots=True)
class PotentialIntensityResult:
    """Structured output of :func:`potential_intensity`.

    Attributes
    ----------
    vmax
        Maximum potential 10 m wind speed (``m/s``).
    pmin
        Minimum central surface pressure (``Pa``).
    t_outflow
        Outflow temperature of the sea-surface saturated parcel (``K``).
    p_outflow
        Outflow level of neutral buoyancy pressure (``Pa``).
    status
        :class:`PotentialIntensityStatus` scalar (for 0D inputs) or ``uint8`` NumPy array.
    diagnostics
        :class:`PotentialIntensityDiagnostics` when ``diagnostics=True``, otherwise ``None``.
    """

    vmax: Any
    pmin: Any
    t_outflow: Any
    p_outflow: Any
    status: PotentialIntensityStatus | np.ndarray
    diagnostics: PotentialIntensityDiagnostics | None = None

    @property
    def ok(self) -> bool | np.ndarray:
        """Boolean mask indicating valid physical equilibrium (``status < 10``)."""
        if isinstance(self.status, PotentialIntensityStatus):
            return self.status.is_ok
        return self.status <= VALID_STATUS_MAX

    def status_counts(self) -> dict[str, int]:
        """Return a mapping of :class:`PotentialIntensityStatus` member names to column counts."""
        return summarize_status_counts(self.status)


def _format_scalar_or_array(arr: np.ndarray, is_scalar: bool, registry: Any, unit: str) -> Any:
    val: Any = float(arr.item()) if is_scalar else arr
    if registry is not None:
        return registry.Quantity(val, unit)
    return val


_DEFAULT_OPTIONS = PotentialIntensityOptions()


def potential_intensity(
    *,
    sst: Any,
    msl: Any,
    p: Any,
    t: Any,
    mixing_ratio: Any = None,
    specific_humidity: Any = None,
    options: PotentialIntensityOptions = _DEFAULT_OPTIONS,
    thermo: ThermoConstants = EMANUEL_THERMO,
    diagnostics: bool = False,
    parallel: bool | Literal["auto"] = "auto",
) -> PotentialIntensityResult:
    """Compute Bister & Emanuel (2002) potential intensity from SI state arrays or Pint Quantities.

    Parameters
    ----------
    sst
        Sea surface temperature in ``K`` with horizontal shape ``(...)``.
    msl
        Mean sea-level pressure in ``Pa`` with horizontal shape ``(...)``.
    p
        Atmospheric pressure levels in ``Pa``, either 1D ``(nlev,)`` shared across all
        columns or per-column ``(..., nlev)``. Both surface-first (decreasing pressure)
        and top-first (increasing pressure) vertical orderings are accepted.
    t
        Environmental air temperature in ``K`` with shape ``(..., nlev)``.
    mixing_ratio, specific_humidity
        Provide **exactly one** of water-vapor ``mixing_ratio`` (``r = m_v / m_d``) or
        ``specific_humidity`` (``q = m_v / (m_d + m_v)``, converted internally via
        ``r = q / (1 - q)``) in ``kg/kg`` with shape ``(..., nlev)``.
    options
        :class:`PotentialIntensityOptions` configuration instance.
    thermo
        :class:`ThermoConstants` preset (default :data:`EMANUEL_THERMO`).
    diagnostics
        When ``True``, populate ``result.diagnostics`` with intermediate CAPE terms,
        Wing et al. (2015) logarithmic decomposition, solver residual, and evaluation counts.
    parallel
        ``"auto"`` (default) uses multi-core OpenMP tiling when called on ``>= 64`` columns
        from the main thread and switches to a GIL-released serial batch kernel inside
        worker threads (e.g. Dask). Pass ``True`` or ``False`` to force either mode.

    Returns
    -------
    PotentialIntensityResult
        Structured potential intensity outputs and per-column
        :class:`PotentialIntensityStatus` codes.
    """
    return _potential_intensity_impl(
        sst=sst,
        msl=msl,
        p=p,
        t=t,
        mixing_ratio=mixing_ratio,
        specific_humidity=specific_humidity,
        options=options,
        thermo=thermo,
        diagnostics=diagnostics,
        parallel=parallel,
        _units_verified=False,
    )


def _potential_intensity_impl(
    *,
    sst: Any,
    msl: Any,
    p: Any,
    t: Any,
    mixing_ratio: Any = None,
    specific_humidity: Any = None,
    options: PotentialIntensityOptions = _DEFAULT_OPTIONS,
    thermo: ThermoConstants = EMANUEL_THERMO,
    diagnostics: bool = False,
    parallel: bool | Literal["auto"] = "auto",
    _units_verified: bool = False,
) -> PotentialIntensityResult:
    if (mixing_ratio is None) == (specific_humidity is None):
        raise ValueError("Provide exactly one of 'mixing_ratio' or 'specific_humidity'.")
    if parallel not in (True, False, "auto"):
        raise ValueError(f"parallel must be True, False, or 'auto', got {parallel!r}.")

    hum_raw = mixing_ratio if mixing_ratio is not None else specific_humidity
    hum_name = "mixing_ratio" if mixing_ratio is not None else "specific_humidity"

    mags, registry = unwrap_pint_inputs(
        [
            ("sst", sst, "K"),
            ("msl", msl, "Pa"),
            ("p", p, "Pa"),
            ("t", t, "K"),
            (hum_name, hum_raw, "kg/kg"),
        ]
    )
    sst_m, msl_m, p_m, t_m, hum_m = mags

    sst_arr = np.asarray(sst_m, dtype=np.float64)
    msl_arr = np.asarray(msl_m, dtype=np.float64)
    p_arr = np.asarray(p_m, dtype=np.float64)
    t_arr = np.asarray(t_m, dtype=np.float64)
    hum_arr = np.asarray(hum_m, dtype=np.float64)

    if t_arr.ndim < 1 or hum_arr.ndim < 1 or p_arr.ndim < 1:
        raise ValueError("'p', 't', and humidity inputs must have at least 1 vertical dimension.")

    nlev = t_arr.shape[-1]
    if hum_arr.shape[-1] != nlev or p_arr.shape[-1] != nlev:
        raise ValueError(
            f"Vertical dimension mismatch along last axis: p={p_arr.shape}, "
            f"t={t_arr.shape}, {hum_name}={hum_arr.shape}."
        )

    horiz_candidates = [sst_arr.shape, msl_arr.shape, t_arr.shape[:-1], hum_arr.shape[:-1]]
    if p_arr.ndim > 1:
        horiz_candidates.append(p_arr.shape[:-1])
    try:
        horiz_shape = np.broadcast_shapes(*horiz_candidates)
    except ValueError as exc:
        raise ValueError(
            f"Incompatible horizontal shapes across inputs: sst={sst_arr.shape}, "
            f"msl={msl_arr.shape}, p={p_arr.shape}, t={t_arr.shape}, {hum_name}={hum_arr.shape}."
        ) from exc

    if registry is None and not _units_verified:
        validate_si_plausibility(
            temperatures=[("sst", sst_arr), ("t", t_arr)],
            pressures=[("msl", msl_arr), ("p", p_arr)],
            humidities=[(hum_name, hum_arr)],
            caller="potential_intensity()",
        )

    if specific_humidity is not None:
        with np.errstate(divide="ignore", invalid="ignore"):
            r_arr = np.where(
                np.isnan(hum_arr),
                np.nan,
                np.where((hum_arr >= 0.0) & (hum_arr < 1.0), hum_arr / (1.0 - hum_arr), np.inf),
            )
    else:
        r_arr = hum_arr

    is_scalar = horiz_shape == ()
    n_cols = int(math.prod(horiz_shape)) if horiz_shape else 1
    full_prof_shape = (*horiz_shape, nlev)

    sst_b = np.broadcast_to(sst_arr, horiz_shape)
    msl_b = np.broadcast_to(msl_arr, horiz_shape)
    t_b = np.broadcast_to(t_arr, full_prof_shape)
    r_b = np.broadcast_to(r_arr, full_prof_shape)

    kopts = options._to_kernel_options()
    use_shared_p = False
    shared_log_p = np.empty(0, dtype=np.float64)

    if p_arr.ndim == 1:
        has_nan_p = bool(np.any(np.isnan(p_arr)))
        has_nonpos_or_inf = bool(np.any(~np.isfinite(p_arr)) or np.any(p_arr <= 0.0))
        if not has_nan_p and not has_nonpos_or_inf and p_arr.size >= 2:
            diffs = np.diff(p_arr)
            if np.all(diffs > 0.0):
                p_arr = p_arr[::-1]
                t_b = t_b[..., ::-1]
                r_b = r_b[..., ::-1]
            elif not np.all(diffs < 0.0):
                raise ValueError(
                    "1D pressure coordinate 'p' must be strictly monotonic (all decreasing or "
                    "all increasing)."
                )
            n_top = int(np.sum(p_arr >= kopts.p_top))
            if n_top >= 2:
                p_sub = np.ascontiguousarray(p_arr[:n_top], dtype=np.float64)
                shared_log_p = np.ascontiguousarray(np.log(p_sub), dtype=np.float64)
                p_2d = p_sub[np.newaxis, :]
                t_b = t_b[..., :n_top]
                r_b = r_b[..., :n_top]
                use_shared_p = True
            else:
                p_2d = np.ascontiguousarray(
                    np.broadcast_to(p_arr, (n_cols, nlev)), dtype=np.float64
                )
        else:
            p_2d = np.ascontiguousarray(np.broadcast_to(p_arr, (n_cols, nlev)), dtype=np.float64)
    else:
        p_b = np.broadcast_to(p_arr, full_prof_shape)
        p_2d = np.ascontiguousarray(p_b.reshape(n_cols, nlev), dtype=np.float64)

    nlev_eff = t_b.shape[-1]
    sst_flat = np.ascontiguousarray(sst_b.reshape(n_cols), dtype=np.float64)
    msl_flat = np.ascontiguousarray(msl_b.reshape(n_cols), dtype=np.float64)
    t_flat = np.ascontiguousarray(t_b.reshape(n_cols, nlev_eff), dtype=np.float64)
    r_flat = np.ascontiguousarray(r_b.reshape(n_cols, nlev_eff), dtype=np.float64)

    vmax_flat = np.empty(n_cols, dtype=np.float64)
    pmin_flat = np.empty(n_cols, dtype=np.float64)
    tout_flat = np.empty(n_cols, dtype=np.float64)
    pout_flat = np.empty(n_cols, dtype=np.float64)
    status_flat = np.empty(n_cols, dtype=np.uint8)

    diag_len = n_cols if diagnostics else 0
    prmw_flat = np.empty(diag_len, dtype=np.float64)
    cstar_flat = np.empty(diag_len, dtype=np.float64)
    cbnd_flat = np.empty(diag_len, dtype=np.float64)
    camb_flat = np.empty(diag_len, dtype=np.float64)
    resid_flat = np.empty(diag_len, dtype=np.float64)
    evals_flat = np.empty(diag_len, dtype=np.int32)
    multi_flat = np.empty(diag_len, dtype=np.bool_)

    if n_cols > 0:
        run_parallel = (parallel is True) or (
            parallel == "auto"
            and n_cols >= 64
            and threading.current_thread() is threading.main_thread()
        )
        batch_fn = solve_pi_batch_parallel if run_parallel else solve_pi_batch_serial
        batch_fn(
            sst_flat,
            msl_flat,
            p_2d,
            t_flat,
            r_flat,
            shared_log_p,
            use_shared_p,
            kopts,
            thermo,
            bool(diagnostics),
            vmax_flat,
            pmin_flat,
            tout_flat,
            pout_flat,
            status_flat,
            prmw_flat,
            cstar_flat,
            cbnd_flat,
            camb_flat,
            resid_flat,
            evals_flat,
            multi_flat,
        )

    vmax_nd = vmax_flat.reshape(horiz_shape)
    pmin_nd = pmin_flat.reshape(horiz_shape)
    tout_nd = tout_flat.reshape(horiz_shape)
    pout_nd = pout_flat.reshape(horiz_shape)
    status_nd = status_flat.reshape(horiz_shape)

    diag_obj: PotentialIntensityDiagnostics | None = None
    if diagnostics:
        prmw_nd = prmw_flat.reshape(horiz_shape)
        cstar_nd = cstar_flat.reshape(horiz_shape)
        cbnd_nd = cbnd_flat.reshape(horiz_shape)
        camb_nd = camb_flat.reshape(horiz_shape)
        resid_nd = resid_flat.reshape(horiz_shape)
        evals_nd = evals_flat.reshape(horiz_shape)
        multi_nd = multi_flat.reshape(horiz_shape)

        eff_arr = _efficiency_si(sst_b, tout_nd, dissipative_heating=options.dissipative_heating)
        diseq_arr = _disequilibrium_si(
            vmax_nd,
            sst_b,
            tout_nd,
            ck_cd=options.ck_cd,
            dissipative_heating=options.dissipative_heating,
        )
        ln_vmax2_arr, ln_eff_arr, ln_diseq_arr, ln_ck_cd_val = _log_decomposition_si(
            vmax_nd,
            sst_b,
            tout_nd,
            ck_cd=options.ck_cd,
            dissipative_heating=options.dissipative_heating,
        )

        diag_obj = PotentialIntensityDiagnostics(
            p_rmw=_format_scalar_or_array(prmw_nd, is_scalar, registry, "Pa"),
            cape_star=_format_scalar_or_array(cstar_nd, is_scalar, registry, "J / kg"),
            cape_boundary=_format_scalar_or_array(cbnd_nd, is_scalar, registry, "J / kg"),
            cape_ambient=_format_scalar_or_array(camb_nd, is_scalar, registry, "J / kg"),
            efficiency=_format_scalar_or_array(eff_arr, is_scalar, registry, "dimensionless"),
            disequilibrium=_format_scalar_or_array(diseq_arr, is_scalar, registry, "J / kg"),
            ln_vmax2=float(ln_vmax2_arr.item()) if is_scalar else ln_vmax2_arr,
            ln_eff=float(ln_eff_arr.item()) if is_scalar else ln_eff_arr,
            ln_diseq=float(ln_diseq_arr.item()) if is_scalar else ln_diseq_arr,
            ln_ck_cd=ln_ck_cd_val,
            residual=_format_scalar_or_array(resid_nd, is_scalar, registry, "Pa"),
            evaluations=int(evals_nd.item()) if is_scalar else evals_nd,
            multiple_equilibria=bool(multi_nd.item()) if is_scalar else multi_nd,
        )

    status_out: PotentialIntensityStatus | np.ndarray = (
        PotentialIntensityStatus(int(status_nd.item())) if is_scalar else status_nd
    )
    return PotentialIntensityResult(
        vmax=_format_scalar_or_array(vmax_nd, is_scalar, registry, "m / s"),
        pmin=_format_scalar_or_array(pmin_nd, is_scalar, registry, "Pa"),
        t_outflow=_format_scalar_or_array(tout_nd, is_scalar, registry, "K"),
        p_outflow=_format_scalar_or_array(pout_nd, is_scalar, registry, "Pa"),
        status=status_out,
        diagnostics=diag_obj,
    )
