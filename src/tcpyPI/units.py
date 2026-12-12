"""Unit handling for Pint quantities and CF-attributed xarray DataArrays.

Supports all four dependency combinations lazily without top-level imports of
``pint``, ``xarray``, or ``pint_xarray``:
1. Raw NumPy arrays in canonical SI (``K``, ``Pa``, ``kg/kg``).
2. ``pint.Quantity`` objects (re-wrapped in the caller's own ``UnitRegistry``).
3. Unquantified ``xarray.DataArray`` objects with CF ``attrs["units"]`` (normalized
   via a built-in meteorological unit table, falling back to ``pint`` for exotic units).
4. ``pint-xarray`` quantified ``DataArray`` objects (re-quantified with the input registry).
"""

from __future__ import annotations

import math
import re
from collections.abc import Sequence
from functools import cache
from typing import Any, Literal

import numpy as np

from ._numba import njit

UnitKind = Literal["temperature", "pressure", "humidity_ratio"]

# Built-in affine conversions ``si = value * scale + offset`` for standard CF/GRIB units.
_CF_UNIT_TABLE: dict[UnitKind, dict[str, tuple[float, float]]] = {
    "temperature": {
        "k": (1.0, 0.0),
        "kelvin": (1.0, 0.0),
        "kelvins": (1.0, 0.0),
        "c": (1.0, 273.15),
        "°c": (1.0, 273.15),
        "degc": (1.0, 273.15),
        "deg_c": (1.0, 273.15),
        "celsius": (1.0, 273.15),
        "degree_c": (1.0, 273.15),
        "degrees_c": (1.0, 273.15),
        "degree c": (1.0, 273.15),
        "degrees c": (1.0, 273.15),
        "degree_celsius": (1.0, 273.15),
        "degrees_celsius": (1.0, 273.15),
        "degree celsius": (1.0, 273.15),
        "degrees celsius": (1.0, 273.15),
    },
    "pressure": {
        "pa": (1.0, 0.0),
        "pascal": (1.0, 0.0),
        "pascals": (1.0, 0.0),
        "n m**-2": (1.0, 0.0),
        "n m-2": (1.0, 0.0),
        "n/m**2": (1.0, 0.0),
        "n/m^2": (1.0, 0.0),
        "hpa": (100.0, 0.0),
        "hectopascal": (100.0, 0.0),
        "hectopascals": (100.0, 0.0),
        "mb": (100.0, 0.0),
        "mbar": (100.0, 0.0),
        "millibar": (100.0, 0.0),
        "millibars": (100.0, 0.0),
        "kpa": (1000.0, 0.0),
        "kilopascal": (1000.0, 0.0),
        "kilopascals": (1000.0, 0.0),
    },
    "humidity_ratio": {
        "kg/kg": (1.0, 0.0),
        "g/g": (1.0, 0.0),
        "1": (1.0, 0.0),
        "dimensionless": (1.0, 0.0),
        "g/kg": (1e-3, 0.0),
        "gram/kilogram": (1e-3, 0.0),
    },
}

_TARGET_SI_UNIT: dict[UnitKind, str] = {
    "temperature": "K",
    "pressure": "Pa",
    "humidity_ratio": "kg/kg",
}

_REJECTED_HUMIDITY_UNITS = {"%", "percent", "rh"}


def as_float_array(values: Any) -> np.ndarray:
    """Return ``values`` as a ``float64`` array; masked ``numpy.ma`` entries become ``NaN``.

    ``np.asarray`` drops the mask of a masked array and exposes the value stored under it,
    which would then be solved as if it had been observed.
    """
    # This boundary is eager. Dask's __array__ can strip the mask from the
    # computed chunks before the isinstance check ever sees it.
    if hasattr(values, "__dask_graph__"):
        values = values.compute()
    if isinstance(values, np.ma.MaskedArray):
        return np.ma.filled(values.astype(np.float64), np.nan)
    return np.asarray(values, dtype=np.float64)


def is_pint_quantity(value: Any) -> bool:
    """Return ``True`` if ``value`` duck-types as a ``pint.Quantity``."""
    return hasattr(value, "_REGISTRY") and hasattr(value, "magnitude") and hasattr(value, "to")


def promote_for_conversion(value: Any) -> Any:
    """Widen half and single precision before applying a unit scale or offset.

    An hPa-to-Pa factor can overflow float16, and adding 273.15 in float32
    can erase a difference at the SST cutoff. Keep masks, units and lazy chunks.
    """
    dtype = getattr(value, "dtype", None)
    if dtype is not None and dtype.kind == "f" and dtype.itemsize < 8:
        return value.astype(np.float64)
    return value


def unwrap_pint_scalar_or_none(value: Any, target_unit: str, name: str) -> float | None:
    """Convert an optional scalar or ``pint.Quantity`` option field to SI ``float``."""
    if value is None:
        return None
    if is_pint_quantity(value):
        return float(promote_for_conversion(value).to(target_unit).magnitude)
    return float(value)


def unwrap_pint_inputs(
    named_inputs: list[tuple[str, Any, str]],
) -> tuple[list[Any], Any]:
    """Unwrap ``pint.Quantity`` inputs to SI magnitudes and validate registry consistency.

    Parameters
    ----------
    named_inputs
        List of ``(param_name, value, target_si_unit)`` triples.

    Returns
    -------
    tuple[list[Any], Any]
        ``(magnitudes, registry)`` where ``registry`` is the shared ``pint.UnitRegistry``
        if inputs are ``pint.Quantity`` objects, or ``None`` if all inputs are raw arrays.
    """
    has_qty = [is_pint_quantity(val) for _, val, _ in named_inputs]
    if not any(has_qty):
        return [val for _, val, _ in named_inputs], None

    # Require all inputs (including dimensionless mass-ratio humidity) to carry Pint units
    # whenever any input is a Pint Quantity, preventing silent g/kg vs kg/kg mix-ups.
    for (name, _val, target_unit), is_qty in zip(named_inputs, has_qty, strict=True):
        if not is_qty:
            raise TypeError(
                f"Mixed Pint Quantity and bare array inputs: '{name}' must also be a "
                f"pint.Quantity compatible with '{target_unit}' when using Pint inputs."
            )

    registry = named_inputs[0][1]._REGISTRY
    magnitudes: list[Any] = []
    for name, val, target_unit in named_inputs:
        if val._REGISTRY is not registry:
            raise ValueError(
                f"Input '{name}' uses a different pint.UnitRegistry instance from earlier "
                "arguments; all Pint inputs must share one UnitRegistry."
            )
        magnitudes.append(promote_for_conversion(val).to(target_unit).magnitude)
    return magnitudes, registry


@cache
def _cf_registry() -> Any:
    """Share a lazy Pint registry for parsing CF metadata outside the built-in table."""
    import pint

    return pint.UnitRegistry()


def undotted_cf_unit(norm: str) -> str:
    """Write UDUNITS dot multiplication ("kg.kg-1") with a space."""
    return re.sub(r"(?<=[A-Za-z0-9])\.(?=[A-Za-z])", " ", norm)


def _udunits_as_pint(unit_str: str) -> str:
    """Rewrite UDUNITS products and exponents ("kg.m-1.s-2") as pint reads them."""
    spaced = undotted_cf_unit(unit_str.strip())
    return re.sub(r"(?<=[A-Za-z])([-+]?\d+)(?![\w.])", r"**\1", spaced)


def _ratio_spelling(unit: str) -> str:
    """Normalize g.kg-1, g kg**-1 and Pint's g / kg to g/kg."""
    unit = re.sub(r"\s*/\s*", "/", undotted_cf_unit(unit.strip()))
    return re.sub(r"\s+(\w+)(?:\*\*|\^)?-1$", r"/\1", unit)


def _lookup_cf_unit(unit_str: str | None, kind: UnitKind) -> tuple[float, float] | None:
    """Look up ``unit_str`` in ``_CF_UNIT_TABLE[kind]``, supporting ``Name(abbr)`` forms."""
    if not unit_str:
        return None
    norm = " ".join(str(unit_str).strip().lower().split())
    table = _CF_UNIT_TABLE[kind]
    if norm in table:
        return table[norm]
    norm = _ratio_spelling(norm) if kind == "humidity_ratio" else undotted_cf_unit(norm)
    if norm in table:
        return table[norm]
    if norm.endswith(")") and "(" in norm:
        prefix, _, inner = norm[:-1].partition("(")
        p_key = prefix.strip()
        i_key = inner.strip()
        if p_key in table and i_key in table and table[p_key] == table[i_key]:
            return table[p_key]
    return None


def cf_unit_is_pressure(unit_str: str | None) -> bool:
    """Return ``True`` if ``unit_str`` is a recognized pressure unit."""
    return _lookup_cf_unit(unit_str, "pressure") is not None


def cf_unit_is_humidity_ratio(unit_str: str | None, *, unscaled_only: bool = False) -> bool:
    """Recognize mass ratios, optionally requiring values already expressed in kg/kg."""
    conversion = _lookup_cf_unit(unit_str, "humidity_ratio")
    if conversion is not None:
        return not unscaled_only or conversion == (1.0, 0.0)
    if not unit_str or unscaled_only:
        return False
    # Pint treats percentages and angles as dimensionless too. Require two actual
    # masses for unfamiliar ratios, including spellings emitted by dequantify().
    parts = _ratio_spelling(unit_str).split("/")
    if len(parts) != 2 or not all(unit.isalpha() for unit in parts):
        return False
    try:
        registry = _cf_registry()
        return all(registry.Quantity(1, unit).check("[mass]") for unit in parts)
    except (ImportError, ValueError, TypeError, AttributeError):
        return False


def resolve_cf_affine_conversion(
    unit_str: str | None,
    kind: UnitKind,
    var_name: str,
) -> tuple[float, float]:
    """Return ``(scale, offset)`` mapping ``unit_str`` to canonical SI for ``kind``.

    Uses the built-in CF/GRIB unit table first; falls back to ``pint`` when installed
    for non-standard units (e.g. ``degF``, ``atm``, ``bar``), which may be written the
    UDUNITS way (``mg.kg-1``, ``dyn cm-2``).
    """
    if not unit_str or not str(unit_str).strip():
        raise ValueError(
            f"Variable '{var_name}' is missing a 'units' attribute; set attrs['units'] "
            f"(expected compatible with '{_TARGET_SI_UNIT[kind]}'), quantify with pint-xarray, "
            "or pass assume_si_units=True if values are already in canonical SI."
        )

    norm = " ".join(str(unit_str).strip().lower().split())
    if kind == "humidity_ratio" and norm in _REJECTED_HUMIDITY_UNITS:
        raise ValueError(
            f"Variable '{var_name}' has relative humidity units {unit_str!r}; "
            "potential_intensity requires mixing_ratio or specific_humidity in mass-ratio units."
        )

    hit = _lookup_cf_unit(unit_str, kind)
    if hit is not None:
        return hit

    table = _CF_UNIT_TABLE[kind]

    target = _TARGET_SI_UNIT[kind]
    try:
        ureg = _cf_registry()
    except ImportError as exc:
        supported = ", ".join(sorted(table))
        raise ValueError(
            f"Unrecognized units {unit_str!r} on '{var_name}' (expected one of: {supported}, "
            f"or install 'pint' to parse arbitrary units compatible with '{target}')."
        ) from exc

    spellings = dict.fromkeys((str(unit_str), _udunits_as_pint(str(unit_str))))
    error: Exception | None = None
    for spelling in spellings:
        try:
            zero_si = float(ureg.Quantity(0.0, spelling).to(target).magnitude)
            one_si = float(ureg.Quantity(1.0, spelling).to(target).magnitude)
        except Exception as exc:
            error = error or exc
            continue
        return (one_si - zero_si), zero_si
    raise ValueError(
        f"Units {unit_str!r} on '{var_name}' are not convertible to '{target}': {error}"
    ) from error


@njit
def _finite_min_max_1d(flat: np.ndarray) -> tuple[float, float, float, bool]:
    """Single-pass zero-allocation finite ``(min, max, first, has_finite)`` scan."""
    v_min = math.inf
    v_max = -math.inf
    v_first = math.nan
    found = False
    for i in range(len(flat)):
        v = flat[i]
        if math.isfinite(v):
            if not found:
                v_min = v
                v_max = v
                v_first = v
                found = True
            else:
                if v < v_min:
                    v_min = v
                if v > v_max:
                    v_max = v
    return v_min, v_max, v_first, found


def _finite_min_max(arr: np.ndarray) -> tuple[float, float, float, bool]:
    if arr.flags.c_contiguous or arr.flags.f_contiguous:
        flat = arr.ravel(order="K")
    else:
        flat = np.ascontiguousarray(arr, dtype=np.float64).ravel()
    return _finite_min_max_1d(flat)


def validate_si_plausibility(
    *,
    temperatures: Sequence[tuple[str, np.ndarray]] = (),
    pressures: Sequence[tuple[str, np.ndarray]] = (),
    humidities: Sequence[tuple[str, np.ndarray]] = (),
    caller: str = "potential_intensity()",
) -> None:
    """Best-effort full-array SI unit plausibility guard for bare NumPy entrypoints.

    Scans all finite elements in a single compiled pass (independent of batch or chunk
    shape) and raises ``ValueError`` when an entire input array unmistakably uses legacy
    units (``degC`` instead of ``K``, ``hPa`` instead of ``Pa``, or values ``> 1`` such as
    ``g/kg`` or ``%`` instead of ``kg/kg``). Note that this guard is necessarily best-effort:
    for example, a very dry column in ``g/kg`` whose values are all ``<= 1`` overlaps valid
    ``kg/kg`` magnitudes; use ``pint.Quantity`` or ``tcpyPI.xarray`` with CF ``units``
    attributes for explicit unit conversion.
    """
    for name, temp_arr in temperatures:
        t_min, t_max, t_first, ok = _finite_min_max(temp_arr)
        if ok and t_min >= -100.0 and t_max <= 100.0:
            raise ValueError(
                f"'{name}' values all lie in [-100, 100] (got {t_first:.3g}), "
                f"which indicates degrees Celsius; {caller} expects SI kelvin (K)."
            )

    for name, press_arr in pressures:
        p_min, p_max, _, ok = _finite_min_max(press_arr)
        if ok and p_min > 0.0 and 100.0 <= p_max <= 1500.0:
            raise ValueError(
                f"'{name}' maximum is {p_max:.3g} (<= 1500), which indicates "
                f"hPa/mbar; {caller} expects SI pascals (Pa)."
            )

    for name, hum_arr in humidities:
        _, h_max, _, ok = _finite_min_max(hum_arr)
        if ok and h_max > 1.0:
            raise ValueError(
                f"'{name}' contains values > 1.0 (max {h_max:.3g}), "
                "which indicates g/kg or percent RH; expected dimensionless mass ratio (kg/kg)."
            )
