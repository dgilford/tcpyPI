"""Lazy SI normalization for the xarray adapter."""

from __future__ import annotations

from typing import Any

import numpy as np

from ._inputs import PIInputs
from .units import (
    _TARGET_SI_UNIT,
    UnitKind,
    cf_unit_is_pressure,
    is_pint_quantity,
    promote_for_conversion,
    resolve_cf_affine_conversion,
)

_KINDS: dict[str, UnitKind] = {
    "sst": "temperature",
    "msl": "pressure",
    "p": "pressure",
    "t": "temperature",
    "mixing_ratio": "humidity_ratio",
    "specific_humidity": "humidity_ratio",
}


def require_xarray() -> Any:
    try:
        import xarray as xr
    except ImportError as exc:
        raise ImportError(
            "tcpyPI.xarray requires 'xarray' to be installed (e.g. `pip install xarray`)."
        ) from exc
    return xr


def is_quantified(da: Any) -> bool:
    return is_pint_quantity(da.variable._data)


def unit_attr(da: Any) -> str | None:
    """Return the non-blank ``attrs["units"]`` of ``da`` as written, else ``None``."""
    units = da.attrs.get("units")
    if units is None or not str(units).strip():
        return None
    return str(units)


def normalize(fields: PIInputs, *, assume_si_units: bool) -> tuple[PIInputs, Any, bool]:
    """Return bare SI arrays, the output registry and whether every unit was verified."""
    arrays = fields.arguments()
    registries = {k: a.variable._data._REGISTRY for k, a in arrays.items() if is_quantified(a)}
    registry = next(iter(registries.values()), None)
    if registry is not None:
        import pint_xarray  # noqa: F401

    verified = True
    for name, da in arrays.items():
        kind = _KINDS[name]
        target = _TARGET_SI_UNIT[kind]
        if name in registries:
            if registries[name] is not registry:
                raise ValueError(
                    f"DataArray '{name}' uses a different pint.UnitRegistry from earlier inputs."
                )
            arrays[name] = promote_for_conversion(da).pint.to(target).pint.dequantify()
            continue

        # pint-xarray may leave a 1D index coordinate in its original CF units.
        if registry is not None and not (name == "p" and da.ndim == 1):
            raise TypeError(
                f"Mixed quantified and unquantified DataArrays: '{name}' must also wrap a "
                f"pint.Quantity compatible with '{target}'."
            )
        units = unit_attr(da)
        if units is None and assume_si_units:
            verified = False
            scale = _assumed_pressure_scale(da) if name == "p" else 1.0
            offset = 0.0
        else:
            scale, offset = resolve_cf_affine_conversion(units, kind, name)
        arrays[name] = _convert(da, scale, offset)

    kind_name = fields.humidity_kind
    si = PIInputs(
        arrays["sst"], arrays["msl"], arrays["p"], arrays["t"], arrays[kind_name], kind_name
    )
    return si, registry, verified


def _convert(da: Any, scale: float, offset: float) -> Any:
    if scale == 1.0 and offset == 0.0:
        return da
    xr = require_xarray()
    with xr.set_options(keep_attrs=True):
        out = promote_for_conversion(da)
        if scale != 1.0:
            out = out * scale
        return out + offset if offset != 0.0 else out


def has_pressure_units(da: Any) -> bool:
    if is_quantified(da):
        return bool(da.variable._data.check("[pressure]"))
    return cf_unit_is_pressure(unit_attr(da))


def pressure_scale(coord: Any, *, assume_si: bool = False) -> float | None:
    """Infer Pa or hPa only from an eager 1D coordinate spanning near-surface pressures.

    An explicitly chosen SI pressure may start aloft. Discovery requires stronger
    evidence, since small values could just as well be level numbers.
    """
    if coord.ndim != 1 or coord.chunks is not None:
        return None
    try:
        values = np.asarray(coord.values, dtype=np.float64)
    except (TypeError, ValueError, OverflowError):
        return None
    finite = values[np.isfinite(values)]
    if finite.size < 2 or finite.min() <= 0.0:
        return None
    maximum = float(finite.max())
    if 500.0 <= maximum <= 1100.0:
        return 100.0
    if 50_000.0 <= maximum <= 115_000.0 or (assume_si and maximum > 1100.0):
        return 1.0
    return None


def _assumed_pressure_scale(da: Any) -> float:
    if da.ndim != 1 or da.chunks is not None:
        return 1.0
    scale = pressure_scale(da, assume_si=True)
    if scale is None:
        raise ValueError(
            f"1D pressure coordinate '{da.name or 'p'}' has no 'units' attribute and "
            "its values are not positive or lie below the hPa (500..1100) range of a "
            "sounding that starts near the surface. Set attrs['units'] explicitly."
        )
    return scale
