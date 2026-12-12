"""Choose the five physical fields for one sounding grid.

Explicit arguments always win. Resolve the surface fields first, locate the
temperature profiles, then restrict both humidity and pressure to that grid.
Only discovery uses the format-specific names at the end of this module.
"""

from __future__ import annotations

from typing import Any, NamedTuple

from ._inputs import HumidityKind, PIInputs, humidity_input
from ._xarray_grid import (
    SoundingGrid,
    attr_text,
    describes_surface,
    feature_dimensions,
    holds_nominal_levels,
    sounding_grid,
    standard_name,
)
from ._xarray_units import (
    has_pressure_units,
    is_quantified,
    pressure_scale,
    require_xarray,
    unit_attr,
)
from .units import cf_unit_is_humidity_ratio


def resolve_dataset(
    ds: Any,
    *,
    sst: Any,
    msl: Any,
    p: Any,
    t: Any,
    mixing_ratio: Any,
    specific_humidity: Any,
    assume_si_units: bool,
) -> tuple[PIInputs, SoundingGrid]:
    xr = require_xarray()
    if not isinstance(ds, xr.Dataset):
        raise TypeError(f"'data' must be an xarray.Dataset or None, got {type(ds).__name__}.")
    if mixing_ratio is not None and specific_humidity is not None:
        raise ValueError("Provide at most one of 'mixing_ratio' or 'specific_humidity'.")

    # NetCDF decoding can leave feature identifiers among the data variables.
    ids = [name for name, var in ds.data_vars.items() if attr_text(var.attrs, "cf_role")]
    if ids:
        ds = ds.set_coords(ids)

    sst = _surface(ds, "sst", sst)
    msl = _surface(ds, "msl", msl)
    t, grid = _temperature(ds, t, set(sst.dims) | set(msl.dims))

    if mixing_ratio is None and specific_humidity is None:
        name, kind = _detect_humidity(ds, grid, assume_si_units)
        humidity = ds[name]
    else:
        kind, spec = humidity_input(mixing_ratio, specific_humidity)
        humidity = _explicit(ds, kind, spec)

    pressure = _explicit(ds, "p", p) if p is not None else _pressure(ds, grid, assume_si_units)
    return PIInputs(sst, msl, pressure, t, humidity, kind), grid


def _explicit(ds: Any, role: str, spec: Any) -> Any:
    if isinstance(spec, str):
        if spec not in ds:
            raise KeyError(f"Variable or coordinate {spec!r} (for '{role}') not in Dataset.")
        return ds[spec]
    if isinstance(spec, require_xarray().DataArray):
        return spec
    raise TypeError(f"Argument '{role}' must be a variable name (str), xarray.DataArray, or None.")


def _surface(ds: Any, role: str, spec: Any) -> Any:
    if spec is not None:
        return _explicit(ds, role, spec)
    names = [str(name) for name, var in ds.data_vars.items() if _matches(role, str(name), var)]
    hint = f"Pass {role}='<var>' explicitly."
    if role == "msl" and not names and any(str(k).lower() in ("sp", "ps") for k in ds.data_vars):
        hint = "Note: surface pressure ('sp'/'ps') is not mean sea-level pressure. " + hint
    return ds[_pick_unique(names, role, ds, hint)]


def _temperature(ds: Any, spec: Any, surface: set[Any]) -> tuple[Any, SoundingGrid]:
    features = feature_dimensions(ds.variables, ds.sizes, attr_text(ds.attrs, "featureType"))
    if spec is not None:
        t = _explicit(ds, "t", spec)
        return t, sounding_grid(t, surface, features)

    # Auto-detection needs evidence of a profile. Explicit temperature can also
    # describe a one-level slice, which the solver reports per column.
    grids = {}
    for name, var in ds.data_vars.items():
        if not _matches("t", str(name), var) or _is_perturbation_var(var.attrs):
            continue
        grid = sounding_grid(var, surface, features)
        if any(
            var.sizes[d] >= 2
            and (d in grid.declared or d not in var.coords or var.coords[d].dtype.kind in "iuf")
            for d in grid.candidates
        ):
            grids[str(name)] = grid
    hint = "Pass t='<var>' explicitly."
    if features:
        hint += " Separate observations belonging to different features before solving a sounding."
    key = _pick_unique(list(grids), "t", ds, hint)
    return ds[key], grids[key]


def _matches(role: str, name: str, var: Any) -> bool:
    rule = _FIELD_RULES[role]
    name = name.lower()
    if name in rule.excluded_names:
        return False
    std = standard_name(var.attrs)
    if std is not None:
        return std in rule.cf_names or (name in rule.names and std in rule.alias_cf_names)
    short = attr_text(var.attrs, "GRIB_shortName").lower()
    return name in rule.names or short in rule.grib_short_names


def _classify_humidity(name: str, var: Any, assume_si_units: bool) -> HumidityKind | None:
    """Identify the water-vapor quantity for a field already on the sounding grid."""
    std = standard_name(var.attrs) or standard_name(var.attrs, "GRIB_cfName")
    units = format(var.variable._data.units, "D") if is_quantified(var) else unit_attr(var)
    # A declared quantity takes precedence over both the variable name and short name.
    for kind in ("mixing_ratio", "specific_humidity"):
        rule = _FIELD_RULES[kind]
        matches = std in rule.cf_names if std else name.lower() in rule.names
        if matches:
            valid = cf_unit_is_humidity_ratio(units) if units else assume_si_units
            return kind if valid else None
    # A bare GRIB shortName ('q') is trusted only with explicit, unambiguous kg/kg units.
    if (
        std is None
        and attr_text(var.attrs, "GRIB_shortName").lower()
        in _FIELD_RULES["specific_humidity"].grib_short_names
        and cf_unit_is_humidity_ratio(units, unscaled_only=True)
    ):
        return "specific_humidity"
    return None


def _detect_humidity(
    ds: Any, grid: SoundingGrid, assume_si_units: bool
) -> tuple[str, HumidityKind]:
    """Return the single humidity profile on this grid."""
    found: list[tuple[str, HumidityKind]] = []
    for name, var in ds.data_vars.items():
        if not grid.accepts(var):
            continue
        kind = _classify_humidity(str(name), var, assume_si_units)
        if kind is not None:
            found.append((str(name), kind))
    if len(found) == 1:
        return found[0]
    if found:
        raise ValueError(f"Multiple humidity variables found {found!r}; pass one explicitly.")
    has_q = any(str(k).lower() == "q" for k in ds.data_vars)
    q_hint = (
        "Variable 'q' lacks unambiguous CF specific_humidity metadata; pass "
        "specific_humidity='q' or mixing_ratio='q' explicitly."
        if has_q
        else "Pass specific_humidity='<var>' or mixing_ratio='<var>' explicitly."
    )
    raise ValueError(f"Could not uniquely auto-detect humidity variable in Dataset. {q_hint}")


def _pressure(ds: Any, grid: SoundingGrid, assume_si_units: bool) -> Any:
    names = _pressure_candidates(ds, grid, assume_si_units)
    if len(names) == 1:
        return ds[names[0]]
    hint = "Pass p='<coord_or_var>' explicitly."
    if not grid.candidates:
        hint = "The dimensions of 't' cannot be the vertical dimension."
    elif any(d in ds.coords and holds_nominal_levels(ds[d]) for d in grid.candidates):
        hint = (
            "The vertical coordinate holds nominal levels (a hybrid, sigma or reference "
            "pressure coordinate). Pass the air pressure of each column as p='<var>'."
        )
    return ds[_pick_unique(names, "p", ds, hint)]


def _pressure_candidates(ds: Any, grid: SoundingGrid, assume_si_units: bool) -> list[str]:
    """Prefer a CF isobaric index, then explicit air pressure, the index, and finally aliases.

    Without a unique vertical dimension, keep all plausible fields for disambiguation.
    """
    vertical = grid.candidates
    if not vertical:
        return []
    axis = vertical[0] if len(vertical) == 1 else None
    bounds = _bounds_variable_names(ds)
    fields: list[str] = []
    aliases: list[str] = []
    index: list[str] = []
    for key, var in ds.variables.items():
        name = str(key)
        std = (standard_name(var.attrs) or "").lower()
        alias = name.lower() in _PRESSURE_COORD_NAMES
        if key != axis and not alias and std != "air_pressure":
            continue
        if key in bounds or not _is_level_pressure(ds[key], grid, std):
            continue

        # A CF declaration identifies the field independently of unit conversion.
        if std == "air_pressure":
            if key == axis:
                return [name]
            if var.ndim == 1 or set(vertical).issubset(var.dims):
                fields.append(name)
                continue
        if _pressure_units_match(ds[key], alias, assume_si_units):
            if key == axis:
                index.append(name)
            elif alias:
                aliases.append(name)

    if axis is None:
        return fields + aliases
    return fields or index or _preferred_aliases(aliases)


def _is_level_pressure(da: Any, grid: SoundingGrid, std: str) -> bool:
    return (
        std in ("", "air_pressure")
        and grid.accepts(da)
        and not describes_surface(da.attrs)
        and not _is_perturbation_var(da.attrs)
        and not holds_nominal_levels(da)
        and (da.ndim != 1 or grid.conflict(da.dims[0]) is None)
    )


def _pressure_units_match(da: Any, alias: bool, assume_si_units: bool) -> bool:
    if is_quantified(da) or unit_attr(da) is not None:
        return has_pressure_units(da)
    if not assume_si_units:
        return False
    if da.ndim > 1:
        return True
    known = alias or attr_text(da.attrs, "long_name").lower() in _PRESSURE_LONG_NAMES
    return known and pressure_scale(da) is not None


def _preferred_aliases(aliases: list[str]) -> list[str]:
    # Case variants have equal priority and must remain ambiguous.
    for alias in _PRESSURE_COORD_NAMES:
        matches = [name for name in aliases if name.lower() == alias]
        if matches:
            return matches
    return []


def _pick_unique(candidates: list[str], role: str, ds: Any, extra_hint: str = "") -> str:
    if len(candidates) == 1:
        return candidates[0]
    avail = ", ".join(repr(str(k)) for k in ds.data_vars)
    if len(candidates) == 0:
        msg = f"Could not uniquely identify '{role}' in Dataset (data_vars: {avail})."
        if extra_hint:
            msg = f"{msg} {extra_hint}"
        raise ValueError(msg)
    raise ValueError(
        f"Ambiguous '{role}' candidates {candidates!r} in Dataset; pass '{role}=...' explicitly."
    )


def _is_perturbation_var(attrs: dict[str, Any]) -> bool:
    for key in ("long_name", "description", "standard_name"):
        val = attrs.get(key)
        if val is not None and "perturbation" in str(val).lower():
            return True
    return False


def _bounds_variable_names(ds: Any) -> set[str]:
    """Names of the cell-bounds variables of ``ds`` (CF ``bounds`` attribute)."""
    names = set()
    for var in ds.variables.values():
        for holder in (var.attrs, var.encoding):
            if holder.get("bounds"):
                names.add(str(holder["bounds"]))
    return names


def _names(text: str) -> frozenset[str]:
    return frozenset(text.split())


class _FieldRule(NamedTuple):
    """Auto-detection rule for one input field; names are compared lower-cased."""

    cf_names: tuple[str, ...]  # CF standard_names that identify the field outright
    names: frozenset[str]  # variable-name aliases, honoured when standard_name is absent
    grib_short_names: tuple[str, ...] = ()  # GRIB_shortName aliases, same condition
    alias_cf_names: tuple[str, ...] = ()  # other standard_names tolerated on a name alias
    excluded_names: frozenset[str] = frozenset()  # never matched, whatever the metadata


_FIELD_RULES: dict[str, _FieldRule] = {
    # Never guess land+ocean skin temperature ('ts' / 'skt') as SST.
    "sst": _FieldRule(
        cf_names=("sea_surface_temperature",),
        names=_names("sst sea_surface_temperature tos tskinwtr wtmp"),
        grib_short_names=("sst", "wtmp"),
        alias_cf_names=("surface_temperature",),
    ),
    # Never guess surface pressure ('sp' / 'ps') as mean sea-level pressure.
    "msl": _FieldRule(
        cf_names=("air_pressure_at_mean_sea_level", "air_pressure_at_sea_level"),
        names=_names("msl mslp mean_sea_level_pressure psl slp prmsl mslet prmsl_gds0_msl"),
        grib_short_names=("msl", "prmsl", "mslet"),
    ),
    # 3D air temperature; 2 m / surface / skin temperatures are excluded by name.
    "t": _FieldRule(
        cf_names=("air_temperature",),
        names=_names("t ta tab temp temperature air_temperature tk tmp tmp_gds0_isbl"),
        grib_short_names=("t", "tmp"),
        excluded_names=_names("t2m 2m_temperature tas ts skt sst tos tskinwtr wtmp"),
    ),
    # The two humidity rules are applied by _classify_humidity, which also checks units.
    "mixing_ratio": _FieldRule(
        cf_names=("humidity_mixing_ratio", "water_vapor_mixing_ratio"),
        names=_names("mixing_ratio humidity_mixing_ratio water_vapor_mixing_ratio qvapor mr rv"),
    ),
    "specific_humidity": _FieldRule(
        cf_names=("specific_humidity",),
        names=_names("specific_humidity hus qv spfh shum spfh_gds0_isbl"),
        grib_short_names=("q", "spfh"),
    ),
}
# Pressure coordinate / variable names (lower-cased) in fallback search order.
_PRESSURE_COORD_NAMES = (
    *"pressure_level isobaricinhpa isobaric plev lev level lv_isbl0".split(),
    *"p pres pressure pa pl pmid".split(),
)
_PRESSURE_LONG_NAMES = ("pressure_level", "pressure", "isobaric surface")
