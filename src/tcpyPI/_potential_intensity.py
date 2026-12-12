"""Primary SI potential intensity API (Bister & Emanuel 2002) for tcpyPI v2."""

from __future__ import annotations

import math
import threading
from dataclasses import dataclass
from typing import Any, Literal

import numpy as np

from ._batch import (
    BatchInputs,
    BatchOutputs,
    solve_pi_batch_parallel,
    solve_pi_batch_serial,
)
from ._column import KernelOptions
from ._inputs import (
    PIInputs,
    as_mixing_ratio,
    pi_arrays,
    pressure_increases,
    validate_missing_policy,
)
from .constants import EMANUEL_THERMO, ThermoConstants
from .diagnostics import _disequilibrium_si, _efficiency_si, _log_decomposition_si
from .status import VALID_STATUS_MAX, PotentialIntensityStatus, SolverTier, summarize_status_counts
from .units import (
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
        Inclusive upper-level pressure bound in ``Pa`` (``5000.0 Pa == 50 hPa``); the solver
        ignores the levels above it. The parcel is lifted to every retained level, and a
        column in which it gets colder there than the range of Bolton's vapor-pressure
        formula (about 30 K) returns :attr:`PotentialIntensityStatus.SOLVER_NONCONVERGENCE`.
        The dry adiabat from the lowest level, ``T_0 * (p / p_0) ** (R_d / c_pd)``, tells
        where that can happen: it crosses 30 K near 0.3 hPa for ``T_0 = 300 K`` and near
        1.1 hPa for ``T_0 = 210 K``, so ``p_top >= 200 Pa`` (2 hPa) covers lowest-level
        temperatures down to about 185 K. A lower ``p_top`` solves for some columns, in
        which condensation keeps the parcel warmer than that adiabat, and fails for others.
        The unit check of bare arrays reads every value, also above ``p_top``: mark missing
        data with ``NaN``, not with a finite fill value.
    sst_min : float | None, default=None
        Optional minimum SST threshold in ``K`` (e.g. ``278.15`` for ``5 °C``); columns
        with ``sst <= sst_min`` receive :attr:`PotentialIntensityStatus.COLD_SST`. ``None``
        disables any arbitrary SST cutoff (scientific choice A1).
    p_rmw_min : float | None, default=None
        Optional lower bound on eyewall pressure in ``Pa`` (e.g. ``40_000.0`` for ``400 hPa``);
        a column with no equilibrium at or above it receives
        :attr:`PotentialIntensityStatus.HYPERCANE_NO_EQUILIBRIUM`. ``None`` uses natural
        mathematical hypercane turnover detection (choice C1). The bound itself is part of
        the domain, so the ``p_rmw`` of one solve can be passed back as the bound of another.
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
        validate_missing_policy(self.subsurface_nans, self.missing_upper_humidity)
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

    #: Eyewall pressure: the lower end of the final root bracket (1e-8 Pa wide), where F >= 0.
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
    #: ``F`` of the reported state, which is the end of that bracket with the smaller ``|F|``.
    residual: Any
    #: Evaluations of the eyewall residual ``F``. The parcel ascents spent on the bounds that
    #: settle the equilibria are not counted; they cost about as much again in the common case.
    evaluations: Any
    multiple_equilibria: Any = False
    #: Highest search stage reached, including on failure. Arrays have dtype int8.
    solver_tier: Any = SolverTier.NOT_RUN

    @property
    def adversarial(self) -> Any:
        """Whether the solver needed a global search, regardless of the physical outcome."""
        return self.solver_tier >= SolverTier.GLOBAL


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
        Wing et al. (2015) logarithmic decomposition, solver residual, evaluation count,
        solver tier and adversarial flag.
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
    fields, registry = pi_arrays(sst, msl, p, t, mixing_ratio, specific_humidity)
    return _solve_pi(
        fields,
        options,
        thermo,
        diagnostics=diagnostics,
        parallel=parallel,
        units_verified=registry is not None,
        registry=registry,
    )


def _solve_pi(
    fields: PIInputs,
    options: PotentialIntensityOptions,
    thermo: ThermoConstants,
    *,
    diagnostics: bool,
    parallel: bool | Literal["auto"],
    units_verified: bool,
    registry: Any = None,
) -> PotentialIntensityResult:
    """Solve one batch of SI arrays, from a NumPy call or one xarray block."""
    if parallel not in (True, False, "auto"):
        raise ValueError(f"parallel must be True, False, or 'auto', got {parallel!r}.")
    shape = _horizontal_shape(fields)
    if not units_verified:
        validate_si_plausibility(
            temperatures=[("sst", fields.sst), ("t", fields.t)],
            pressures=[("msl", fields.msl), ("p", fields.p)],
            humidities=[(fields.humidity_kind, fields.humidity)],
            caller="potential_intensity()",
        )

    kernel_options = options._to_kernel_options()
    inputs = _batch_inputs(fields, shape, kernel_options.p_top)
    n_cols = math.prod(shape)
    out = _allocate_outputs(n_cols, diagnostics)
    if n_cols:
        # Keep Dask workers serial by default to avoid nested parallelism.
        run_parallel = parallel is True or (
            parallel == "auto"
            and n_cols >= 64
            and threading.current_thread() is threading.main_thread()
        )
        solve = solve_pi_batch_parallel if run_parallel else solve_pi_batch_serial
        solve(inputs, kernel_options, thermo, bool(diagnostics), out)
    return _result(out, shape, registry, inputs.sst, options, diagnostics)


def _horizontal_shape(fields: PIInputs) -> tuple[int, ...]:
    """The last axis counts levels. Only the horizontal axes may broadcast."""
    sst_arr, msl_arr, p_arr, t_arr, hum_arr, hum_name = fields
    if t_arr.ndim < 1 or hum_arr.ndim < 1 or p_arr.ndim < 1:
        raise ValueError("'p', 't', and humidity inputs must have at least 1 vertical dimension.")

    nlev = t_arr.shape[-1]
    if hum_arr.shape[-1] != nlev or p_arr.shape[-1] != nlev:
        raise ValueError(
            f"Vertical dimension mismatch along last axis: p={p_arr.shape}, "
            f"t={t_arr.shape}, {hum_name}={hum_arr.shape}."
        )

    try:
        return np.broadcast_shapes(
            sst_arr.shape, msl_arr.shape, p_arr.shape[:-1], t_arr.shape[:-1], hum_arr.shape[:-1]
        )
    except ValueError as exc:
        raise ValueError(
            f"Incompatible horizontal shapes across inputs: sst={sst_arr.shape}, "
            f"msl={msl_arr.shape}, p={p_arr.shape}, t={t_arr.shape}, {hum_name}={hum_arr.shape}."
        ) from exc


def _batch_inputs(fields: PIInputs, shape: tuple[int, ...], p_top: float) -> BatchInputs:
    """Broadcast views before trimming the levels and materializing contiguous columns."""
    n_cols = math.prod(shape)
    profile_shape = (*shape, fields.t.shape[-1])
    t = np.broadcast_to(fields.t, profile_shape)
    r = np.broadcast_to(as_mixing_ratio(fields.humidity, fields.humidity_kind), profile_shape)
    p = fields.p

    # A shared pressure grid can be oriented, truncated and logged once for every column.
    # Per-column or missing pressures go to prepare_sounding for individual status codes.
    shared_log_p = np.empty(0)
    if p.ndim == 1 and p.size >= 2 and np.all(np.isfinite(p) & (p > 0.0)):
        if pressure_increases(p):
            p, t, r = p[::-1], t[..., ::-1], r[..., ::-1]
        n_top = int(np.sum(p >= p_top))
        if n_top >= 2:
            p = np.ascontiguousarray(p[:n_top])
            t, r = t[..., :n_top], r[..., :n_top]
            shared_log_p = np.log(p)

    nlev = t.shape[-1]
    pressure = (
        p[None, :] if shared_log_p.size else np.broadcast_to(p, profile_shape).reshape(n_cols, nlev)
    )
    return BatchInputs(
        np.ascontiguousarray(np.broadcast_to(fields.sst, shape).reshape(n_cols)),
        np.ascontiguousarray(np.broadcast_to(fields.msl, shape).reshape(n_cols)),
        np.ascontiguousarray(pressure),
        np.ascontiguousarray(t.reshape(n_cols, nlev)),
        np.ascontiguousarray(r.reshape(n_cols, nlev)),
        shared_log_p,
    )


def _allocate_outputs(n_cols: int, diagnostics: bool) -> BatchOutputs:
    n_diag = n_cols if diagnostics else 0
    return BatchOutputs(
        vmax=np.empty(n_cols),
        pmin=np.empty(n_cols),
        t_outflow=np.empty(n_cols),
        p_outflow=np.empty(n_cols),
        status=np.empty(n_cols, dtype=np.uint8),
        p_rmw=np.empty(n_diag),
        cape_star=np.empty(n_diag),
        cape_boundary=np.empty(n_diag),
        cape_ambient=np.empty(n_diag),
        residual=np.empty(n_diag),
        evaluations=np.empty(n_diag, dtype=np.int32),
        multiple_equilibria=np.empty(n_diag, dtype=np.bool_),
        solver_tier=np.empty(n_diag, dtype=np.int8),
    )


def _result(
    out: BatchOutputs,
    horiz_shape: tuple[int, ...],
    registry: Any,
    sst: np.ndarray,
    options: PotentialIntensityOptions,
    diagnostics: bool,
) -> PotentialIntensityResult:
    """Restore the caller's shape, scalar types and optional Pint registry."""

    def fmt(arr: np.ndarray, unit: str | None = None) -> Any:
        value = arr.reshape(horiz_shape) if horiz_shape else arr.item()
        if registry is not None and unit is not None:
            return registry.Quantity(value, unit)
        return value

    diag_obj: PotentialIntensityDiagnostics | None = None
    if diagnostics:
        vmax_nd = out.vmax.reshape(horiz_shape)
        tout_nd = out.t_outflow.reshape(horiz_shape)
        sst_b = sst.reshape(horiz_shape)
        diss = options.dissipative_heating
        eff_arr = _efficiency_si(sst_b, tout_nd, dissipative_heating=diss)
        diseq_arr = _disequilibrium_si(vmax_nd, eff_arr, options.ck_cd)
        logs = _log_decomposition_si(vmax_nd, eff_arr, options.ck_cd)
        diag_obj = PotentialIntensityDiagnostics(
            p_rmw=fmt(out.p_rmw, "Pa"),
            cape_star=fmt(out.cape_star, "J / kg"),
            cape_boundary=fmt(out.cape_boundary, "J / kg"),
            cape_ambient=fmt(out.cape_ambient, "J / kg"),
            efficiency=fmt(eff_arr, "dimensionless"),
            disequilibrium=fmt(diseq_arr, "J / kg"),
            ln_vmax2=logs.ln_vmax2,
            ln_eff=logs.ln_eff,
            ln_diseq=logs.ln_diseq,
            ln_ck_cd=logs.ln_ck_cd,
            residual=fmt(out.residual, "Pa"),
            evaluations=fmt(out.evaluations),
            multiple_equilibria=fmt(out.multiple_equilibria),
            solver_tier=fmt(out.solver_tier)
            if horiz_shape
            else SolverTier(int(out.solver_tier[0])),
        )

    return PotentialIntensityResult(
        vmax=fmt(out.vmax, "m / s"),
        pmin=fmt(out.pmin, "Pa"),
        t_outflow=fmt(out.t_outflow, "K"),
        p_outflow=fmt(out.p_outflow, "Pa"),
        status=PotentialIntensityStatus(int(out.status[0]))
        if not horiz_shape
        else out.status.reshape(horiz_shape),
        diagnostics=diag_obj,
    )
