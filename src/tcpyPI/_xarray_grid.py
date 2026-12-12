"""Identify a sounding grid from coordinates, independently of field names and units conversion.

Surface dimensions and CF feature instances identify columns. Declared levels
take priority among the remaining axes. Pressure and humidity must share those
levels with temperature without adding new dimensions.
"""

from __future__ import annotations

import datetime
import re
from typing import Any, NamedTuple

import numpy as np

from ._inputs import PIInputs
from ._xarray_units import has_pressure_units


class SoundingGrid(NamedTuple):
    """Dimensions left by column metadata and the subset explicitly declared as levels."""

    dimensions: set[Any]
    possible: list[Any]
    declared: list[Any]
    scalar_level: Any | None

    @property
    def candidates(self) -> list[Any]:
        return self.declared or self.possible

    def accepts(self, var: Any) -> bool:
        """A profile must share a vertical axis and introduce no extra columns."""
        dims = set(var.dims)
        return dims <= self.dimensions and not dims.isdisjoint(self.candidates)

    def conflict(self, dim: Any) -> str | None:
        if dim in self.declared:
            return None
        if self.declared:
            return f"'t' has the vertical dimension {self.declared[0]!r}"
        if self.scalar_level is not None:
            return (
                f"'t' carries the scalar vertical coordinate {self.scalar_level!r}, as one level "
                f"of a sliced dataset does (drop {self.scalar_level!r} if unrelated to 't')"
            )
        return None


def sounding_grid(t: Any, surface_dims: set[Any], feature_dims: set[Any]) -> SoundingGrid:
    """Classify each axis once, keeping the order of the temperature dimensions."""
    possible, declared = [], []
    columns = surface_dims | feature_dims
    along: dict[Any, list[Any]] = {d: [] for d in t.dims}
    roles = set()
    one_profile = False
    scalar_level = None
    for name, coord in t.coords.items():
        role = attr_text(coord.attrs, "cf_role").lower()
        if role:
            roles.add(role)
            if coord.ndim == 1:
                columns.update(coord.dims)
            if coord.ndim == 0 and role == "profile_id":
                one_profile = True
        if coord.ndim == 1:
            along[coord.dims[0]].append(coord)
        elif coord.ndim == 0 and scalar_level is None and _declares_vertical(coord):
            scalar_level = name

    station_series = "timeseries_id" in roles and "profile_id" not in roles
    for dim, coords in along.items():
        if dim in columns or str(dim).lower() in _NON_VERTICAL_DIM_NAMES:
            continue
        if station_series and any(_declares_time(c) for c in coords):
            continue
        index = t.coords[dim] if dim in t.coords else None
        if index is not None and _declares_non_vertical(index):
            continue

        level = (
            _declares_vertical(index)
            if index is not None
            else str(dim).lower() in _VERTICAL_DIM_NAMES
        )
        # A single drifting sonde can measure time and position along the ascent.
        if not level and not one_profile and any(_labels_columns(c) for c in coords):
            continue
        possible.append(dim)
        if level or any(_declares_vertical(c, axis_only=True) for c in coords):
            declared.append(dim)

    return SoundingGrid(set(t.dims) | surface_dims, possible, declared, scalar_level)


def _labels_columns(coord: Any) -> bool:
    return str(coord.name).lower() in _NON_VERTICAL_DIM_NAMES or _declares_non_vertical(coord)


def vertical_dimension(fields: PIInputs, axes: SoundingGrid) -> str:
    """Choose one shared profile dimension, honoring a 1D pressure and declared levels."""
    sst_da, msl_da, p_da, t_da, hum_da, _ = fields
    shared = [d for d in axes.possible if d in hum_da.dims and d in p_da.dims]
    all_dims = (
        f"sst={sst_da.dims}, msl={msl_da.dims}, p={p_da.dims}, t={t_da.dims}, "
        f"humidity={hum_da.dims}"
    )
    declare = "Declare the vertical dimension with attrs['axis'] = 'Z' on its coordinate."
    if p_da.ndim == 1:
        vdim = p_da.dims[0]
        if vdim not in t_da.dims or vdim not in hum_da.dims:
            raise ValueError(
                f"Vertical pressure dimension {vdim!r} must appear on both 't' ({t_da.dims}) "
                f"and humidity ({hum_da.dims})."
            )
        if vdim not in shared:
            raise ValueError(
                f"The dimension {vdim!r} of the 1-D pressure cannot be the vertical dimension: "
                f"it belongs to the surface fields or its coordinates declare time, a "
                f"horizontal position or a station, profile or record ({all_dims}). Pass the "
                f"pressure of the levels as p=..., or, if {vdim!r} is the vertical, make that "
                f"pressure its index with swap_dims()."
            )
        shared = [vdim]
    elif len(shared) > 1:
        shared = [d for d in shared if d in axes.declared]
    if len(shared) != 1:
        raise ValueError(
            f"Could not uniquely determine vertical dimension from dims: {all_dims}. {declare}"
        )
    against = axes.conflict(shared[0])
    if against is not None:
        raise ValueError(
            f"The dimension {shared[0]!r} is not declared vertical and {against} ({all_dims}). "
            f"{declare}"
        )
    return str(shared[0])


def feature_dimensions(variables: Any, sizes: Any, feature_type: str = "") -> set[Any]:
    """Dimensions explicitly indexing features, station times or samples of multiple instances."""
    columns: set[Any] = set()
    for name, var in variables.items():
        if attr_text(var.attrs, "cf_role") or (
            var.ndim == 1 and standard_name(var.attrs) == "realization"
        ):
            columns.update(var.dims)
        if feature_type.lower() == "timeseries" and (
            str(name).lower() == "time"
            or attr_text(var.attrs, "axis").upper() == "T"
            or standard_name(var.attrs) == "time"
            or var.dtype.kind == "M"
        ):
            columns.update(var.dims)
        if var.ndim != 1:
            continue
        # CF contiguous ragged counts map each instance to samples; indexed ragged
        # arrays carry the instance number of each sample. Neither requires reading data.
        sample = var.attrs.get("sample_dimension")
        if sample in sizes and var.size > 1:
            columns.add(sample)
        instance = var.attrs.get("instance_dimension")
        if instance and (instance not in sizes or sizes[instance] > 1):
            columns.update(var.dims)
    return columns


def attr_text(attrs: dict[str, Any], key: str) -> str:
    return str(attrs.get(key, "")).strip()


def standard_name(attrs: dict[str, Any], key: str = "standard_name") -> str | None:
    raw = attrs.get(key)
    if raw is None:
        return None
    s = str(raw).strip()
    if not s or s.lower() == "unknown":
        return None
    return s


def _declares_vertical(coord: Any, *, axis_only: bool = False) -> bool:
    """A level index may be identified by name or units; an auxiliary axis needs Z or positive."""
    attrs = coord.attrs
    if describes_surface(attrs):
        return False
    if attr_text(attrs, "axis").upper() == "Z" or attr_text(attrs, "positive").lower() in (
        "up",
        "down",
    ):
        return True
    return not axis_only and (
        str(coord.name).lower() in _VERTICAL_DIM_NAMES
        or (standard_name(attrs) or "").lower() in _VERTICAL_STD_NAMES
        or has_pressure_units(coord)
        or holds_nominal_levels(coord)
    )


def _is_time_like(coord: Any) -> bool:
    """Return whether ``coord`` holds dates or durations, decoded or still encoded.

    Decoded times are ``datetime64`` / ``timedelta64``, or ``cftime`` objects for the
    calendars NumPy lacks; xarray then moves the CF ``units`` ("days since ...") from
    ``attrs`` to ``encoding``. Other objects (numbers, names, ``None``) are labels. The
    values of a lazy (Dask) coordinate are not read: its metadata must say it.
    """
    if coord.dtype.kind in "mM":
        return True
    if any(
        " since " in attr_text(holder, "units").lower() for holder in (coord.attrs, coord.encoding)
    ):
        return True
    if coord.dtype.kind != "O" or getattr(coord, "chunks", None) is not None:
        return False
    sample = next((value for value in coord.values.flat if value is not None), None)
    if isinstance(sample, (datetime.date, datetime.timedelta, np.datetime64, np.timedelta64)):
        return True
    return all(hasattr(sample, attr) for attr in ("year", "month", "day"))


def _declares_non_vertical(coord: Any) -> bool:
    """Return whether ``coord`` declares time, a horizontal position or a feature instance.

    The last is the CF ``cf_role`` of the identifier of a station, profile or trajectory.
    """
    attrs = coord.attrs
    return (
        bool(attr_text(attrs, "cf_role"))
        or attr_text(attrs, "axis").upper() in _NON_VERTICAL_AXES
        or (standard_name(attrs) or "").lower() in _NON_VERTICAL_STD_NAMES
        or attr_text(attrs, "units").lower() in _HORIZONTAL_UNITS
        or _is_time_like(coord)
    )


def _declares_time(coord: Any) -> bool:
    attrs = coord.attrs
    return (
        attr_text(attrs, "axis").upper() == "T"
        or (standard_name(attrs) or "").lower() == "time"
        or _is_time_like(coord)
    )


def holds_nominal_levels(da: Any) -> bool:
    """Hybrid coordinates and reference pressures label levels, not the air in a column.

    Look in both attrs and encoding for CF formula terms after coordinate decoding.
    A physical field such as "air pressure on hybrid levels" remains usable.
    """
    attrs = da.attrs
    if attr_text(attrs, "formula_terms") or attr_text(da.encoding, "formula_terms"):
        return True
    std_name = (standard_name(attrs) or "").lower()
    if std_name.startswith("atmosphere_") and std_name.endswith("_coordinate"):
        return True
    if std_name == "air_pressure":
        return False
    long_name = " ".join(re.findall(r"[a-z]+", attr_text(attrs, "long_name").lower()))
    words = set(long_name.split())
    if not _NOMINAL_VALUE_WORDS.isdisjoint(words):
        # "reference" describes many things: only a pressure is a reference pressure.
        return "pressure" in words or has_pressure_units(da)
    return not _MODEL_LEVEL_WORDS.isdisjoint(words) and not _PRESSURE_FIELD_RE.search(long_name)


def describes_surface(attrs: dict[str, Any]) -> bool:
    """Surface quantities and reference pressures can accompany every level of a sounding."""
    std = (standard_name(attrs) or "").lower()
    if std:
        return std.startswith("surface_") or (
            "pressure" in std and std != "air_pressure" and not std.endswith("_coordinate")
        )
    words = " ".join(re.findall(r"[a-z0-9]+", attr_text(attrs, "long_name").lower()))
    return bool(_SURFACE_PRESSURE_RE.search(words))


# A long_name with one of these phrases declares a pressure that is not that of a level:
# the surface or sea-level pressure of a column, or the constant of a hybrid formula.
_SURFACE_PRESSURE_RE = re.compile(
    r"\b(surface|sea level|station|reference) (air )?pressure\b"
    r"|\b(air )?pressure (at|of|on) (the )?(mean )?(surface|ground|sea level)\b"
    r"|\bpressure reduced to\b"
)
# A long_name with "air pressure" or "pressure on / at ..." describes a pressure field, also
# where it goes on to name a model-level system ("pressure on hybrid levels").
_PRESSURE_FIELD_RE = re.compile(r"\bair pressure\b|\bpressure (on|at|of|in)\b")
# Words of a long_name: the values are nominal / the variable belongs to a model-level system.
_NOMINAL_VALUE_WORDS = frozenset("approx approximate nominal ref reference".split())
_MODEL_LEVEL_WORDS = frozenset("hybrid sigma eta".split())
# Dimensions that are never the vertical of a sounding, by name, CF axis, standard name and
# units; and the names and standard names that mark a dimension as the vertical.
_NON_VERTICAL_DIM_NAMES = frozenset(
    "time valid_time date step lead_time forecast_time init_time".split()
    + "member realization ensemble number bnds bounds nbnds nv".split()
    + "lat lon latitude longitude rlat rlon nlat nlon x y xc yc".split()
    + "south_north west_east ni nj ncol ncells cell site station".split()
)
_NON_VERTICAL_AXES = ("T", "X", "Y")
_NON_VERTICAL_STD_NAMES = frozenset(
    "time forecast_reference_time forecast_period realization latitude longitude".split()
    + "grid_latitude grid_longitude projection_x_coordinate projection_y_coordinate".split()
)
_HORIZONTAL_UNITS = frozenset(
    f"{degree}{sep}{direction}"
    for degree in ("degree", "degrees")
    for sep in ("_", "")
    for direction in ("north", "east", "n", "e")
)
_VERTICAL_DIM_NAMES = frozenset(
    "pressure_level isobaricinhpa isobaric plev lev level lv_isbl0 levels nlev mlev".split()
    + "p pres pressure bottom_top model_level model_level_number hybrid sigma".split()
    + "generalvertical generalverticallayer".split()
    + "height altitude z".split()
)
_VERTICAL_STD_NAMES = frozenset("air_pressure altitude height model_level_number".split())
