"""xarray Dataset and DataArray interface for potential intensity calculations.

Supports CF-attributed ``xarray.DataArray`` objects (without requiring ``pint``),
metadata-stripped SI ``DataArray`` objects (such as outputs of ``xarray`` arithmetic),
``pint-xarray`` quantified ``DataArray`` objects, multi-Dataset GRIB sequences from
``cfgrib.open_datasets()``, and cloud-native ARCO-ERA5 / WeatherBench2 Zarr stores.
"""

from __future__ import annotations

import datetime
import re
from collections.abc import Sequence
from typing import TYPE_CHECKING, Any, Literal, NamedTuple

import numpy as np

from ._potential_intensity import PotentialIntensityOptions, _potential_intensity_impl
from .constants import EMANUEL_THERMO, ThermoConstants
from .status import cf_status_attrs
from .units import (
    UnitKind,
    cf_unit_is_humidity_ratio,
    cf_unit_is_pressure,
    is_pint_quantity,
    resolve_cf_affine_conversion,
    undotted_cf_unit,
)

if TYPE_CHECKING:
    import xarray as xr

ARCO_ERA5_ZARR_URL: str = "gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"

__all__ = [
    "ARCO_ERA5_ZARR_URL",
    "identify_dataset_variables",
    "open_arco_era5",
    "potential_intensity",
]

_HumidityKind = Literal["mixing_ratio", "specific_humidity"]


def _names(text: str) -> frozenset[str]:
    return frozenset(text.split())


class _FieldRule(NamedTuple):
    """Auto-detection rule for one input field; names are compared lower-cased."""

    cf_names: tuple[str, ...]  # CF standard_names that identify the field outright
    names: frozenset[str]  # variable-name aliases, honoured when standard_name is absent
    grib_short_names: tuple[str, ...] = ()  # GRIB_shortName aliases, same condition
    alias_cf_names: tuple[str, ...] = ()  # other standard_names tolerated on a name alias
    excluded_names: frozenset[str] = frozenset()  # never matched, whatever the metadata
    profile: bool = False  # needs a non-horizontal dim and must not be a perturbation field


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
        profile=True,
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
_RELATIVE_HUMIDITY_UNITS = ("%", "percent", "rh")
# Units accepted for a humidity field identified only by its GRIB_shortName.
_GRIB_MASS_RATIO_UNITS = ("kg/kg", "kg kg**-1", "kg kg-1", "kg kg^-1", "1", "dimensionless")
# Pressure coordinate / variable names (lower-cased) in fallback search order.
_PRESSURE_COORD_NAMES = (
    *"pressure_level isobaricinhpa isobaric plev lev level lv_isbl0".split(),
    *"p pres pressure pa pl pmid".split(),
)
_PRESSURE_LONG_NAMES = ("pressure_level", "pressure", "isobaric surface")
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
_GRIB_SCALAR_LEVEL_COORDS = ("surface", "meanSea", "heightAboveGround", "entireAtmosphere")
_ARCO_PI_VARIABLES = (
    "sea_surface_temperature",
    "mean_sea_level_pressure",
    "temperature",
    "specific_humidity",
)

# Canonical SI ``(kind, unit)`` of every potential_intensity() input.
_SI_TARGETS: dict[str, tuple[UnitKind, str]] = {
    "sst": ("temperature", "K"),
    "msl": ("pressure", "Pa"),
    "p": ("pressure", "Pa"),
    "t": ("temperature", "K"),
    "mixing_ratio": ("humidity_ratio", "kg/kg"),
    "specific_humidity": ("humidity_ratio", "kg/kg"),
}


class _OutputField(NamedTuple):
    """CF metadata and dtype of one output variable."""

    long_name: str | None = None
    units: str | None = None  # CF ``units`` attribute
    dtype: Any = np.float64

    def cf_attrs(self) -> dict[str, Any]:
        attrs = {"units": self.units, "long_name": self.long_name}
        return {key: val for key, val in attrs.items() if val is not None}


_RESULT_FIELDS: dict[str, _OutputField] = {
    "vmax": _OutputField("Maximum potential tropical cyclone 10 m wind speed", "m s-1"),
    "pmin": _OutputField("Minimum potential central pressure", "Pa"),
    "t_outflow": _OutputField("Outflow temperature", "K"),
    "p_outflow": _OutputField("Outflow level of neutral buoyancy pressure", "Pa"),
    "status": _OutputField(dtype=np.uint8),  # attributes come from cf_status_attrs()
}
_DIAGNOSTIC_FIELDS: dict[str, _OutputField] = {
    "p_rmw": _OutputField("Eyewall surface pressure at radius of maximum winds", "Pa"),
    "cape_star": _OutputField("Saturation CAPE at radius of maximum winds", "J kg-1"),
    "cape_boundary": _OutputField("Boundary-layer CAPE at radius of maximum winds", "J kg-1"),
    "cape_ambient": _OutputField("Ambient environmental CAPE", "J kg-1"),
    "efficiency": _OutputField("Tropical cyclone thermodynamic Carnot efficiency", "1"),
    "disequilibrium": _OutputField("Air-sea thermodynamic disequilibrium", "J kg-1"),
    "ln_vmax2": _OutputField("Natural logarithm of squared potential intensity ln(vmax^2)"),
    "ln_eff": _OutputField("Natural logarithm of tropical cyclone efficiency"),
    "ln_diseq": _OutputField("Natural logarithm of thermodynamic disequilibrium"),
    "residual": _OutputField("Eyewall pressure fixed-point residual of the reported state", "Pa"),
    "evaluations": _OutputField(
        "Number of eyewall residual evaluations (bounds not counted)", dtype=np.int32
    ),
    "multiple_equilibria": _OutputField(
        "Whether column supports multiple locally stable eyewall equilibria", dtype=np.bool_
    ),
}
# CF ``units`` attribute -> unit applied when re-quantifying outputs with pint-xarray.
_PINT_UNITS = {"m s-1": "m / s", "Pa": "Pa", "K": "K", "J kg-1": "J / kg", "1": "dimensionless"}


def _require_xarray() -> Any:
    try:
        import xarray as xr
    except ImportError as exc:
        raise ImportError(
            "tcpyPI.xarray requires 'xarray' to be installed (e.g. `pip install xarray`)."
        ) from exc
    return xr


def _da_is_pint(da: Any) -> bool:
    return is_pint_quantity(da.variable._data)


def _attr_text(attrs: dict[str, Any], key: str) -> str:
    return str(attrs.get(key, "")).strip()


def _norm_std_name(attrs: dict[str, Any]) -> str | None:
    raw = attrs.get("standard_name")
    if raw is None:
        return None
    s = str(raw).strip()
    if not s or s.lower() == "unknown":
        return None
    return s


def _cf_units(da: Any) -> str | None:
    """Return the non-blank ``attrs["units"]`` of ``da`` as written, else ``None``."""
    units = da.attrs.get("units")
    if units is None or not str(units).strip():
        return None
    return str(units)


def _norm_units(attrs: dict[str, Any]) -> str:
    """Return ``attrs["units"]`` lower-cased with collapsed whitespace (``""`` if absent)."""
    raw = attrs.get("units")
    return "" if raw is None else " ".join(str(raw).strip().lower().split())


def _infer_1d_pressure_coord_scale(da: Any) -> tuple[float, float] | None:
    """Infer ``hPa`` vs ``Pa`` scale for an un-attributed 1D pressure coordinate.

    A Dask-backed array is not inspected: reading its values would compute it.
    """
    if da.ndim != 1 or getattr(da, "chunks", None) is not None:
        return None
    try:
        vals = np.asarray(da.values, dtype=np.float64)
    except Exception:
        return None
    finite = vals[np.isfinite(vals)]
    if finite.size < 2 or float(np.min(finite)) <= 0.0:
        return None
    p_max = float(np.max(finite))
    if 500.0 <= p_max <= 1100.0:
        return (100.0, 0.0)
    if 50_000.0 <= p_max <= 115_000.0:
        return (1.0, 0.0)
    return None


def _is_perturbation_var(attrs: dict[str, Any]) -> bool:
    for key in ("long_name", "description", "standard_name"):
        val = attrs.get(key)
        if val is not None and "perturbation" in str(val).lower():
            return True
    return False


def _holds_nominal_levels(da: Any) -> bool:
    """Return whether ``da`` holds nominal levels instead of the pressure of each column.

    That is so for a CF parametric vertical coordinate (hybrid, sigma, ...), whose pressures
    vary from column to column and follow from ``formula_terms`` (xarray keeps that attribute
    in ``encoding`` under ``decode_coords="all"``). It is also so for a pressure whose
    ``long_name`` says it: FV3 and GFDL FMS history files label their axis ``pfull``
    "ref full pressure level" in hPa with no CF marker. Such values must not be read as
    pressures even when they carry pressure units, whether the variable is the dimension
    coordinate, an auxiliary coordinate (after ``swap_dims``) or a data variable (after
    ``reset_coords``).

    A variable whose ``long_name`` names a model-level system ("hybrid level at midpoints",
    "hybrid pressure levels at layer midpoints") is nominal as well, unless that name
    describes a pressure field ("air pressure on hybrid levels", "pressure at hybrid
    levels") the way ``standard_name="air_pressure"`` does. Nothing else tells the pressures
    of a column from the reference axis, and the rule depends neither on where the variable
    is stored nor on its dimensions, so selecting, squeezing, broadcasting or concatenating
    columns does not change what is read.
    """
    attrs = da.attrs
    if _attr_text(attrs, "formula_terms") or _attr_text(da.encoding, "formula_terms"):
        return True
    std_name = (_norm_std_name(attrs) or "").lower()
    if std_name.startswith("atmosphere_") and std_name.endswith("_coordinate"):
        return True
    if std_name == "air_pressure":
        return False
    long_name = " ".join(re.findall(r"[a-z]+", _attr_text(attrs, "long_name").lower()))
    words = set(long_name.split())
    if not _NOMINAL_VALUE_WORDS.isdisjoint(words):
        # "reference" describes many things: only a pressure is a reference pressure.
        return "pressure" in words or _da_has_pressure_units(da)
    return not _MODEL_LEVEL_WORDS.isdisjoint(words) and not _PRESSURE_FIELD_RE.search(long_name)


def _is_surface_or_reference_pressure(attrs: dict[str, Any]) -> bool:
    """Return whether ``attrs`` declare a pressure that is not the pressure of a level.

    Such are the surface and sea-level pressure of a column and the constant of a hybrid
    formula (CAM ``P0``, "reference pressure"), by CF ``standard_name`` or by ``long_name``.
    """
    std_name = (_norm_std_name(attrs) or "").lower()
    if std_name:
        return (
            "pressure" in std_name
            and std_name != "air_pressure"
            and not std_name.endswith("_coordinate")
        )
    long_name = " ".join(re.findall(r"[a-z0-9]+", _attr_text(attrs, "long_name").lower()))
    return bool(_SURFACE_PRESSURE_RE.search(long_name))


def _describes_the_surface(attrs: dict[str, Any]) -> bool:
    """Return whether ``attrs`` describe the surface of a column, not one of its levels.

    Such are its surface, sea-level or reference pressure, and anything with a CF
    ``standard_name`` of the surface: ``surface_altitude`` is the elevation of a station.
    """
    std_name = (_norm_std_name(attrs) or "").lower()
    return std_name.startswith("surface_") or _is_surface_or_reference_pressure(attrs)


def _is_other_pressure(attrs: dict[str, Any]) -> bool:
    """Return whether ``attrs`` declare something other than the air pressure of a level.

    A CF ``standard_name`` settles it, as it does for the other fields: a model level number
    or a surface pressure under a name from the pressure list is not the pressure. So does a
    ``long_name`` that speaks of the surface, sea-level or reference pressure.
    """
    std_name = (_norm_std_name(attrs) or "").lower()
    return (bool(std_name) and std_name != "air_pressure") or _is_surface_or_reference_pressure(
        attrs
    )


def _bounds_variable_names(ds: Any) -> set[str]:
    """Names of the cell-bounds variables of ``ds`` (CF ``bounds`` attribute)."""
    names = set()
    for var in ds.variables.values():
        for holder in (var.attrs, var.encoding):
            if holder.get("bounds"):
                names.add(str(holder["bounds"]))
    return names


def _has_vertical_axis_attrs(coord: Any) -> bool:
    """Return whether ``coord`` carries CF ``axis="Z"`` or ``positive``.

    A coordinate whose ``standard_name`` is of the surface (``surface_altitude``, with
    ``positive="up"``) carries them as the elevation of a station and is no level axis.
    """
    attrs = coord.attrs
    if (_norm_std_name(attrs) or "").lower().startswith("surface_"):
        return False
    return _attr_text(attrs, "axis").upper() == "Z" or _attr_text(attrs, "positive").lower() in (
        "up",
        "down",
    )


def _declares_vertical(coord: Any) -> bool:
    """Return whether the attributes of ``coord`` declare a vertical coordinate.

    CF identifies one by ``axis="Z"``, by ``positive``, or by units of pressure alone (CF
    conventions, section 4.3). A surface, sea-level or reference pressure has those units
    and is no level.
    """
    if _has_vertical_axis_attrs(coord):
        return True
    if _describes_the_surface(coord.attrs):
        return False
    return (
        (_norm_std_name(coord.attrs) or "").lower() in _VERTICAL_STD_NAMES
        or _da_has_pressure_units(coord)
        or _holds_nominal_levels(coord)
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
        " since " in _attr_text(holder, "units").lower() for holder in (coord.attrs, coord.encoding)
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
        bool(_attr_text(attrs, "cf_role"))
        or _attr_text(attrs, "axis").upper() in _NON_VERTICAL_AXES
        or (_norm_std_name(attrs) or "").lower() in _NON_VERTICAL_STD_NAMES
        or _attr_text(attrs, "units").lower() in _HORIZONTAL_UNITS
        or _is_time_like(coord)
    )


def _declares_time(coord: Any) -> bool:
    attrs = coord.attrs
    return (
        _attr_text(attrs, "axis").upper() == "T"
        or (_norm_std_name(attrs) or "").lower() == "time"
        or _is_time_like(coord)
    )


def _feature_roles(da: Any) -> tuple[bool, bool]:
    """Return ``(is one profile, is a time series)`` by the CF ``cf_role`` coordinates of ``da``.

    A scalar coordinate with ``cf_role="profile_id"`` identifies a single profile (CF
    discrete sampling geometries). ``cf_role="timeseries_id"`` with no profile identifier
    identifies the time series of a station, whose observations run along time.
    """
    roles = {_attr_text(coord.attrs, "cf_role").lower(): coord.ndim for coord in da.coords.values()}
    return roles.get("profile_id") == 0, "timeseries_id" in roles and "profile_id" not in roles


def _auxiliary_coords_along(da: Any, dim: Any) -> list[Any]:
    """The one-dimensional coordinates of ``da`` along ``dim`` other than its index."""
    return [c for name, c in da.coords.items() if name != dim and c.dims == (dim,)]


def _can_be_vertical(da: Any, dim: Any, *, discovery: bool = True) -> bool:
    """Return whether dimension ``dim`` of ``da`` can be the vertical of a sounding.

    Time, ensemble, horizontal and cell-bounds dimensions cannot, by their name or by what
    their coordinate declares. A dimension with neither a declaration nor a level name is
    described by its auxiliary coordinates: the latitude, the time or the identifier of each
    station, profile or record makes it run over columns or observations. Those of a declared
    level axis do not, where they are the drift of a sonde, and neither do those of a single
    identified profile (a scalar ``cf_role="profile_id"`` coordinate). In the identified time
    series of a station (``cf_role="timeseries_id"``) the dimension that carries the time is
    not the vertical, even when it is indexed by the pressure measured at each time.

    While variables are being discovered, a dimension of length one (a 2 m field keeps a
    ``height`` of that length) or labelled with strings cannot be the vertical either; these
    two screens do not apply once the variables are settled (``discovery=False``), where
    :func:`_identify_vertical_dim` weighs them.
    """
    if str(dim).lower() in _NON_VERTICAL_DIM_NAMES or (discovery and da.sizes[dim] < 2):
        return False
    auxiliary = _auxiliary_coords_along(da, dim)
    one_profile, time_series = _feature_roles(da)
    index = da.coords[dim] if dim in da.coords else None
    if index is not None:
        if _has_vertical_axis_attrs(index):
            return True
        if _declares_non_vertical(index) or (discovery and index.dtype.kind not in "iuf"):
            return False
    if time_series and any(_declares_time(c) for c in auxiliary):
        return False
    if index is not None and _declares_vertical(index):
        return True
    if str(dim).lower() in _VERTICAL_DIM_NAMES or one_profile:
        return True
    return not any(
        _declares_non_vertical(c) or str(c.name).lower() in _NON_VERTICAL_DIM_NAMES
        for c in auxiliary
    )


def _is_marked_vertical(da: Any, dim: Any) -> bool:
    """Return whether ``dim`` of ``da`` is declared vertical.

    Its coordinate declares it, its name is a level name, or an auxiliary coordinate along it
    carries CF ``axis="Z"`` or ``positive`` (the level axis after ``swap_dims``). The
    altitude of each station carries those too, so a dimension that cannot be the vertical
    is not marked by them.
    """
    if not _can_be_vertical(da, dim, discovery=False):
        return False
    if dim in da.coords and _declares_vertical(da.coords[dim]):
        return True
    return str(dim).lower() in _VERTICAL_DIM_NAMES or any(
        _has_vertical_axis_attrs(c) for c in _auxiliary_coords_along(da, dim)
    )


def _prefer_marked_vertical(da: Any, dims: list[Any]) -> list[Any]:
    """Narrow several candidate dimensions to those declared vertical, when there are any."""
    marked = [d for d in dims if _is_marked_vertical(da, d)] if len(dims) > 1 else []
    return marked or dims


def _vertical_dims(da: Any, horiz_dims: set[Any]) -> list[Any]:
    """Dimensions of ``da`` that are not horizontal and can be the vertical of a sounding.

    A dimension declared vertical (CF ``axis="Z"``, ``positive``, a level name) takes
    precedence over undeclared ones, so surface fields without the horizontal dimensions of
    the profiles (scalars broadcast over a grid) do not leave the choice open.
    """
    dims = [d for d in da.dims if d not in horiz_dims and _can_be_vertical(da, d)]
    return _prefer_marked_vertical(da, dims)


def _evidence_of_another_vertical(t_da: Any, vdim: Any, eligible: list[Any]) -> str | None:
    """Say what tells that the vertical of ``t_da`` is not its undeclared dimension ``vdim``.

    Another dimension is declared vertical, or ``t`` carries a scalar vertical coordinate.
    The latter is what ``isel`` leaves of the level axis: ``t`` is then one level, and its
    other dimensions run over columns. A scalar surface, sea-level or reference pressure is
    not a level, and neither is the elevation of the surface (``surface_altitude``).
    """
    if _is_marked_vertical(t_da, vdim):
        return None
    for dim in eligible:
        if dim != vdim and _is_marked_vertical(t_da, dim):
            return f"'t' has the vertical dimension {dim!r}"
    for name, coord in t_da.coords.items():
        if coord.ndim != 0 or name in t_da.dims or _describes_the_surface(coord.attrs):
            continue
        if _declares_vertical(coord) or str(name).lower() in _VERTICAL_DIM_NAMES:
            return (
                f"'t' carries the scalar vertical coordinate {name!r}, as one level of a "
                f"sliced dataset does (drop {name!r} if it does not belong to 't')"
            )
    return None


def _has_vertical_dim(var: Any, horiz_dims: set[Any]) -> bool:
    return bool(_vertical_dims(var, horiz_dims))


def _open_vertical_dims(t_da: Any, horiz_dims: set[Any]) -> list[Any]:
    """Dimensions of a settled ``t`` that can be its vertical, whatever their length or labels."""
    return [
        d for d in t_da.dims if d not in horiz_dims and _can_be_vertical(t_da, d, discovery=False)
    ]


def _vertical_dims_of_t(t_da: Any, horiz_dims: set[Any]) -> list[Any]:
    """Candidate vertical dimensions of a settled ``t``, for finding its pressure and humidity.

    Those of the search (:func:`_vertical_dims`) when there are any. A ``t`` named by the
    caller may have none: its level axis is one level long (``isel(lev=[0])``) or labelled
    with strings. The dimensions that can still be the vertical then stand in, so the same
    variables are found as on the full, numbered axis.
    """
    found = _vertical_dims(t_da, horiz_dims)
    return found or _prefer_marked_vertical(t_da, _open_vertical_dims(t_da, horiz_dims))


def _da_has_pressure_units(da: Any, *, allow_1d_coord_inference: bool = False) -> bool:
    if _da_is_pint(da):
        return bool(da.variable._data.check("[pressure]"))
    units = _cf_units(da)
    if units is not None:
        return cf_unit_is_pressure(units)
    if allow_1d_coord_inference:
        return _infer_1d_pressure_coord_scale(da) is not None
    return False


def _da_has_humidity_ratio_units(da: Any, *, allow_missing: bool = False) -> bool:
    if _da_is_pint(da):
        return bool(da.variable._data.check("[]"))
    units = _cf_units(da)
    if units is None:
        return allow_missing
    return cf_unit_is_humidity_ratio(units)


def _drop_grib_scalar_coords(item: Any) -> Any:
    drop_c = [c for c in _GRIB_SCALAR_LEVEL_COORDS if c in item.coords and c not in item.dims]
    return item.drop_vars(drop_c) if drop_c else item


def _merge_dataset_sequence(datasets: Sequence[Any]) -> Any:
    """Merge a sequence of Datasets (e.g. ``cfgrib.open_datasets('era5.grib')``)."""
    xr = _require_xarray()
    if not datasets:
        raise ValueError("Empty Dataset sequence passed to potential_intensity().")
    cleaned: list[Any] = []
    for item in datasets:
        if not isinstance(item, xr.Dataset):
            raise TypeError(
                f"Expected xarray.Dataset elements in sequence, got {type(item).__name__}."
            )
        cleaned.append(_drop_grib_scalar_coords(item))
    _validate_shared_coordinates(cleaned)
    return xr.merge(cleaned, compat="no_conflicts", join="exact")


def _validate_shared_coordinates(items: Sequence[Any]) -> None:
    """Ensure shared coordinates (including scalar vs indexed) do not conflict across inputs."""
    xr = _require_xarray()
    coord_sets: list[Any] = []
    scalar_map: dict[str, list[Any]] = {}
    indexed_map: dict[str, list[Any]] = {}
    for item in items:
        cleaned = _drop_grib_scalar_coords(item)
        for cname, coord in cleaned.coords.items():
            cname_s = str(cname)
            if coord.ndim == 0 and cname_s not in cleaned.dims:
                scalar_map.setdefault(cname_s, []).append(coord)
            else:
                indexed_map.setdefault(cname_s, []).append(coord)
        if len(cleaned.coords) > 0:
            coord_sets.append(cleaned.coords.to_dataset())

    for cname0 in sorted(set(scalar_map) & set(indexed_map)):
        scalars = scalar_map[cname0]
        indexed = indexed_map[cname0]
        singleton_match = all(ic.ndim == 1 and ic.size == 1 for ic in indexed) and all(
            np.array_equal(np.asarray(ic.values).reshape(1), np.asarray(sc.values).reshape(1))
            for ic in indexed
            for sc in scalars
        )
        if not singleton_match:
            raise xr.MergeError(
                f"Conflicting coordinate {cname0!r}: cannot combine a scalar coordinate "
                f"with an indexed coordinate; drop the scalar {cname0!r} coordinate "
                "explicitly if broadcasting is intended."
            )
    if len(coord_sets) >= 2:
        xr.merge(coord_sets, compat="no_conflicts", join="exact")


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


def _matches_field(rule: _FieldRule, name: str, var: Any, horiz_dims: set[Any]) -> bool:
    """Return whether data variable ``var`` called ``name`` satisfies ``rule``."""
    name_low = name.lower()
    if name_low in rule.excluded_names:
        return False
    if rule.profile and (not _has_vertical_dim(var, horiz_dims) or _is_perturbation_var(var.attrs)):
        return False
    std = _norm_std_name(var.attrs)
    if std is not None:
        # An explicit CF standard_name overrides variable-name and GRIB aliases.
        return std in rule.cf_names or (name_low in rule.names and std in rule.alias_cf_names)
    grib_short = _attr_text(var.attrs, "GRIB_shortName").lower()
    return name_low in rule.names or grib_short in rule.grib_short_names


def _classify_humidity(
    name: str,
    var: Any,
    horiz_dims: set[Any],
    assume_si_units: bool,
    t_vertical: list[Any],
    grid_dims: set[Any],
) -> _HumidityKind | None:
    """Classify data variable ``var`` as a mass-ratio humidity profile, or ``None``.

    A profile lies along a candidate vertical dimension of ``t`` (``t_vertical``): the
    near-surface humidity of the same columns (CMIP ``huss``) does not. It also lies on the
    grid of ``t`` and the surface fields (``grid_dims``): the humidity of other stations,
    with a dimension of its own, would be paired with every column of ``t``.
    """
    if not set(var.dims) <= grid_dims:
        return None
    if t_vertical:
        if not any(d in var.dims for d in t_vertical):
            return None
    elif not _has_vertical_dim(var, horiz_dims):
        return None
    std = _norm_std_name(var.attrs)
    units_str = _norm_units(var.attrs)
    if std == "relative_humidity" or units_str in _RELATIVE_HUMIDITY_UNITS:
        return None
    mr_rule = _FIELD_RULES["mixing_ratio"]
    sh_rule = _FIELD_RULES["specific_humidity"]
    name_low = name.lower()
    if _da_has_humidity_ratio_units(var, allow_missing=assume_si_units):
        # Consult explicit CF standard_name / GRIB_cfName BEFORE variable-name aliases!
        if std in mr_rule.cf_names:
            return "mixing_ratio"
        if std in sh_rule.cf_names or _attr_text(var.attrs, "GRIB_cfName") in sh_rule.cf_names:
            return "specific_humidity"
        if std is None and name_low in mr_rule.names:
            return "mixing_ratio"
        if std is None and name_low in sh_rule.names:
            return "specific_humidity"
    # A bare GRIB shortName ('q') is trusted only with explicit, unambiguous kg/kg units.
    if (
        std is None
        and _attr_text(var.attrs, "GRIB_shortName").lower() in sh_rule.grib_short_names
        and _da_has_humidity_ratio_units(var, allow_missing=False)
        and (_da_is_pint(var) or undotted_cf_unit(units_str) in _GRIB_MASS_RATIO_UNITS)
    ):
        return "specific_humidity"
    return None


def _detect_humidity(
    ds: Any, t_da: Any, horiz_dims: set[Any], assume_si_units: bool
) -> tuple[str, _HumidityKind]:
    """Return ``(name, kind)`` of the single humidity profile variable in ``ds``."""
    found: dict[_HumidityKind, list[str]] = {"mixing_ratio": [], "specific_humidity": []}
    t_vertical = _vertical_dims_of_t(t_da, horiz_dims)
    grid_dims = set(t_da.dims) | horiz_dims
    for k, var in ds.data_vars.items():
        kind = _classify_humidity(str(k), var, horiz_dims, assume_si_units, t_vertical, grid_dims)
        if kind is not None:
            found[kind].append(str(k))
    mr_cands = found["mixing_ratio"]
    sh_cands = found["specific_humidity"]
    if len(mr_cands) + len(sh_cands) > 1:
        raise ValueError(
            f"Multiple humidity variables found (mixing_ratio={mr_cands!r}, "
            f"specific_humidity={sh_cands!r}); pass one explicitly."
        )
    if mr_cands:
        return mr_cands[0], "mixing_ratio"
    if sh_cands:
        return sh_cands[0], "specific_humidity"
    has_q = any(str(k).lower() == "q" for k in ds.data_vars)
    q_hint = (
        "Variable 'q' lacks unambiguous CF specific_humidity metadata; pass "
        "specific_humidity='q' or mixing_ratio='q' explicitly."
        if has_q
        else "Pass specific_humidity='<var>' or mixing_ratio='<var>' explicitly."
    )
    raise ValueError(f"Could not uniquely auto-detect humidity variable in Dataset. {q_hint}")


def _pressure_candidates(
    ds: Any, t_da: Any, horiz_dims: set[Any], assume_si_units: bool
) -> list[str]:
    """Return the candidate pressure coordinates / per-column pressure variables in ``ds``.

    The coordinate of the vertical dimension of ``t`` is preferred when there is exactly one
    such dimension; otherwise ``_PRESSURE_COORD_NAMES`` are searched, and then the variables
    and auxiliary coordinates with ``standard_name="air_pressure"`` on the vertical dimension
    of ``t`` (more than one is reported as ambiguous; with that dimension open, an N-D one
    spans every candidate and a 1-D one names it). An axis that does not itself carry
    that standard name yields to another variable that does: a dataset on pressure levels has
    none, and one on model levels has the pressures there.

    A candidate must lie on the grid of ``t``: cell bounds, variables with a dimension that
    ``t`` and the surface fields lack, and pressures on another vertical axis are passed over.
    So are nominal levels and variables that declare another quantity.

    Without units (``assume_si_units``) an N-D variable is taken at its word and so is a 1-D
    one with ``standard_name="air_pressure"``, whose values the unit normalization then
    checks; a 1-D variable known by its name alone must also hold values that look like Pa
    or hPa of a sounding that starts near the surface.
    """
    extra_dims = _vertical_dims_of_t(t_da, horiz_dims)
    bounds = _bounds_variable_names(ds)
    grid_dims = set(t_da.dims) | horiz_dims
    open_dims = _open_vertical_dims(t_da, horiz_dims)

    def reads_as_pressure(da: Any, *, by_values: bool) -> bool:
        if _da_has_pressure_units(da, allow_1d_coord_inference=assume_si_units and by_values):
            return True
        if not assume_si_units or _cf_units(da) is not None or _da_is_pint(da):
            return False
        return da.ndim > 1 or (_norm_std_name(da.attrs) or "").lower() == "air_pressure"

    def on_grid(name: str) -> bool:
        var = ds[name]
        return (
            name not in bounds
            and set(var.dims) <= grid_dims
            and (not extra_dims or any(d in extra_dims for d in var.dims))
            and not _is_perturbation_var(var.attrs)
        )

    def spans_the_vertical(var: Any) -> bool:
        if var.ndim == 1:  # names the vertical, unless the final choice would refuse it
            return (
                var.dims[0] in extra_dims
                and _evidence_of_another_vertical(t_da, var.dims[0], open_dims) is None
            )
        return bool(extra_dims) and all(d in var.dims for d in extra_dims)

    by_std_name = [
        str(name)
        for name, var in ds.variables.items()
        if name not in ds.dims
        and (_norm_std_name(var.attrs) or "").lower() == "air_pressure"
        and spans_the_vertical(ds[name])
        and on_grid(str(name))
        and reads_as_pressure(ds[name], by_values=False)
    ]

    def axis_or_fields(name: str) -> list[str]:
        is_air_pressure = (_norm_std_name(ds[name].attrs) or "").lower() == "air_pressure"
        return [name] if is_air_pressure or not by_std_name else by_std_name

    if len(extra_dims) == 1 and extra_dims[0] in ds.coords:
        vdim = str(extra_dims[0])
        coord = ds.coords[vdim]
        known_axis = (
            vdim.lower() in _PRESSURE_COORD_NAMES
            or _attr_text(coord.attrs, "long_name").lower() in _PRESSURE_LONG_NAMES
        )
        if not (
            _is_perturbation_var(coord.attrs)
            or _holds_nominal_levels(coord)
            or _is_other_pressure(coord.attrs)
        ) and reads_as_pressure(coord, by_values=known_axis):
            return axis_or_fields(vdim)
    # With the vertical of t settled the first name on the list wins. While it is open (more
    # than one dimension could be it, counting those the search screens out for their length
    # or labels) the pressure is what settles it: every name and every variable that declares
    # ``air_pressure`` counts, and two are ambiguous.
    settled = len(extra_dims) < 2 and (
        len(open_dims) < 2 or all(_is_marked_vertical(t_da, d) for d in extra_dims)
    )
    by_lower = {str(k).lower(): str(k) for k in list(ds.coords) + list(ds.data_vars)}
    found: list[str] = []
    for low_name in _PRESSURE_COORD_NAMES:
        if low_name not in by_lower:
            continue
        actual_name = by_lower[low_name]
        cand_da = ds[actual_name]
        if not on_grid(actual_name) or _holds_nominal_levels(cand_da):
            continue
        if _is_other_pressure(cand_da.attrs):
            continue  # a model level number or a surface pressure under a name from the list
        if not reads_as_pressure(cand_da, by_values=True):
            continue
        if cand_da.ndim == 1:
            if _evidence_of_another_vertical(t_da, cand_da.dims[0], open_dims) is not None:
                continue  # the choice of the vertical dimension would refuse it
            hits = axis_or_fields(actual_name)
        elif any(d in open_dims for d in cand_da.dims):
            hits = [actual_name]
        else:
            continue
        if settled:
            return hits
        found += [name for name in hits if name not in found]
    return found + [name for name in by_std_name if name not in found]


def identify_dataset_variables(
    ds: Any,
    *,
    sst: str | Any | None = None,
    msl: str | Any | None = None,
    p: str | Any | None = None,
    t: str | Any | None = None,
    mixing_ratio: str | Any | None = None,
    specific_humidity: str | Any | None = None,
    assume_si_units: bool = False,
) -> dict[str, Any]:
    """Resolve atmospheric/ocean variables from an ``xarray.Dataset`` strictly and resiliently.

    Recognizes ERA5 (legacy CDS, 2024+ CDS-Beta, ARCO-ERA5/WeatherBench2 Zarr, ``cfgrib``),
    MERRA-2, CMIP6, GFS/NCEP/CFSR, JRA-55/JRA-3Q, post-processed WRF (``QVAPOR`` as
    ``mixing_ratio``, ``tk``, ``slp``, ``pressure``), and RCEMIP conventions while never
    confusing surface pressure (``sp`` / ``ps``) with mean sea-level pressure, WRF
    perturbation fields with full state variables, or relative humidity with mass ratios.
    """
    xr = _require_xarray()
    if not isinstance(ds, xr.Dataset):
        raise TypeError(f"'data' must be an xarray.Dataset or None, got {type(ds).__name__}.")
    if mixing_ratio is not None and specific_humidity is not None:
        raise ValueError("Provide at most one of 'mixing_ratio' or 'specific_humidity'.")

    def _resolve_explicit(spec: Any, arg_name: str) -> Any:
        if isinstance(spec, str):
            if spec not in ds:
                raise KeyError(
                    f"Variable or coordinate {spec!r} (for '{arg_name}') not in Dataset."
                )
            return ds[spec]
        if isinstance(spec, xr.DataArray):
            return spec
        raise TypeError(
            f"Argument '{arg_name}' must be a variable name (str), xarray.DataArray, or None."
        )

    def _resolve_field(spec: Any, role: str, horiz_dims: set[Any], hint: str) -> Any:
        if spec is not None:
            return _resolve_explicit(spec, role)
        rule = _FIELD_RULES[role]
        cands = [
            str(k)
            for k, var in ds.data_vars.items()
            if _matches_field(rule, str(k), var, horiz_dims)
        ]
        return ds[_pick_unique(cands, role, ds, hint)]

    has_sp = any(str(k).lower() in ("sp", "ps") for k in ds.data_vars)
    msl_hint = (
        "Note: surface pressure ('sp'/'ps') is not mean sea-level pressure; "
        "pass msl='<var>' explicitly."
        if has_sp
        else "Pass msl='<var>' explicitly."
    )
    sst_da = _resolve_field(sst, "sst", set(), "Pass sst='<var>' explicitly.")
    msl_da = _resolve_field(msl, "msl", set(), msl_hint)
    horiz_dims = set(sst_da.dims) | set(msl_da.dims)
    t_da = _resolve_field(t, "t", horiz_dims, "Pass t='<var>' explicitly.")

    humidity_kind: _HumidityKind
    if mixing_ratio is not None:
        hum_da = _resolve_explicit(mixing_ratio, "mixing_ratio")
        humidity_kind = "mixing_ratio"
    elif specific_humidity is not None:
        hum_da = _resolve_explicit(specific_humidity, "specific_humidity")
        humidity_kind = "specific_humidity"
    else:
        hum_name, humidity_kind = _detect_humidity(ds, t_da, horiz_dims, assume_si_units)
        hum_da = ds[hum_name]

    if p is not None:
        p_da = _resolve_explicit(p, "p")
    else:
        extra_dims = _vertical_dims_of_t(t_da, horiz_dims)
        p_cands = _pressure_candidates(ds, t_da, horiz_dims, assume_si_units)
        p_hint = "Pass p='<coord_or_var>' explicitly."
        if any(d in ds.coords and _holds_nominal_levels(ds[d]) for d in extra_dims):
            p_hint = (
                "The vertical coordinate holds nominal levels (a hybrid, sigma or reference "
                "pressure coordinate); pass the air pressure of each column as p='<var>'."
            )
        p_da = ds[_pick_unique(p_cands, "p", ds, p_hint)]

    return {
        "sst": sst_da,
        "msl": msl_da,
        "p": p_da,
        "t": t_da,
        "humidity": hum_da,
        "humidity_kind": humidity_kind,
    }


def _scale_offset_preserve_coord_attrs(da: Any, scale: float, offset: float) -> Any:
    xr = _require_xarray()
    out = da
    if scale != 1.0 or offset != 0.0:
        with xr.set_options(keep_attrs=True):
            if scale != 1.0:
                out = out * scale
            if offset != 0.0:
                out = out + offset
    return out


def _resolve_da_si_scale_offset(
    da: Any, kind: UnitKind, name: str, *, assume_si_units: bool = False
) -> tuple[float, float, bool]:
    """Return ``(scale, offset, units_explicitly_verified)`` for ``da``."""
    units = _cf_units(da)
    if units is not None:
        sc, off = resolve_cf_affine_conversion(units, kind, name)
        return sc, off, True

    if not assume_si_units:
        resolve_cf_affine_conversion(None, kind, name)

    # A 1-D pressure without units whose largest value looks like hPa (500..1100) is taken
    # as hPa; anything larger is Pa, as assume_si_units says. A Dask array is not inspected.
    if name == "p" and kind == "pressure" and da.ndim == 1 and getattr(da, "chunks", None) is None:
        inferred = _infer_1d_pressure_coord_scale(da)
        if inferred is not None:
            return inferred[0], inferred[1], False
        vals = np.asarray(da.values, dtype=np.float64)
        finite = vals[np.isfinite(vals)]
        if finite.size < 2 or float(np.min(finite)) <= 0.0 or float(np.max(finite)) <= 1100.0:
            raise ValueError(
                f"1D pressure coordinate '{da.name or name}' has no 'units' attribute and "
                "its values are not positive or lie below the hPa (500..1100) range of a "
                "sounding that starts near the surface; set attrs['units'] explicitly."
            )
    return 1.0, 0.0, False


def _normalize_da_to_si(
    da: Any,
    kind: UnitKind,
    target_unit: str,
    name: str,
    expect_pint: bool,
    shared_registry: Any,
    *,
    assume_si_units: bool = False,
) -> tuple[Any, Any, bool]:
    """Return ``(da in SI without pint units, shared pint registry, units_verified)``."""
    if expect_pint and _da_is_pint(da):
        import pint_xarray  # noqa: F401

        reg = da.variable._data._REGISTRY
        if shared_registry is None:
            shared_registry = reg
        elif reg is not shared_registry:
            raise ValueError(
                f"DataArray '{name}' uses a different pint.UnitRegistry from earlier inputs."
            )
        dequant = da.pint.to(target_unit).pint.dequantify()
        return dequant, shared_registry, True

    # Among pint-quantified inputs only a 1D pressure index coordinate may stay unquantified.
    if expect_pint and not (name == "p" and da.ndim == 1):
        raise TypeError(
            f"Mixed quantified and unquantified DataArrays: '{name}' must also wrap a "
            f"pint.Quantity compatible with '{target_unit}'."
        )
    scale, offset, verified = _resolve_da_si_scale_offset(
        da, kind, name, assume_si_units=assume_si_units
    )
    scaled = _scale_offset_preserve_coord_attrs(da, scale, offset)
    return scaled, (shared_registry if expect_pint else None), verified


def _identify_vertical_dim(sst_da: Any, msl_da: Any, p_da: Any, t_da: Any, hum_da: Any) -> str:
    """Return the dimension the soundings run along, or raise when the inputs leave it open.

    It is a dimension shared by ``t``, the humidity and ``p`` that the surface fields lack
    and that is not declared as time, horizontal or a list of stations, profiles or records
    (by its own coordinate or, failing that, by its auxiliary ones). A 1-D ``p`` names it.
    Otherwise a dimension declared vertical takes precedence, whatever its length or labels:
    one level is not a sounding, and the kernel then says so for each column. More than one
    undeclared dimension is an error, and so is an undeclared choice when the coordinates of
    ``t`` declare another vertical, because solving along the wrong dimension returns finite
    winds across columns.
    """
    horiz_dims = set(sst_da.dims) | set(msl_da.dims)
    eligible = _open_vertical_dims(t_da, horiz_dims)
    shared = [d for d in eligible if d in hum_da.dims and d in p_da.dims]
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
        shared = [d for d in shared if _is_marked_vertical(t_da, d)]
    if len(shared) != 1:
        raise ValueError(
            f"Could not uniquely determine vertical dimension from dims: {all_dims}. {declare}"
        )
    against = _evidence_of_another_vertical(t_da, shared[0], eligible)
    if against is not None:
        raise ValueError(
            f"The dimension {shared[0]!r} is not declared vertical and {against} ({all_dims}). "
            f"{declare}"
        )
    return str(shared[0])


def _check_single_vertical_chunk(da: Any, vdim: str, name: str) -> None:
    chunks = getattr(da, "chunks", None)
    if chunks is not None and vdim in da.dims:
        axis = da.dims.index(vdim)
        if len(chunks[axis]) > 1:
            raise ValueError(
                f"Vertical dimension {vdim!r} on '{name}' is split across {len(chunks[axis])} "
                f"Dask chunks; rechunk to a single vertical chunk via `.chunk({{{vdim!r}: -1}})`."
            )


def _orient_slice_for_coord(coord: Any, sel_val: Any) -> Any:
    """Adapt ``slice(low, high)`` to descending coordinates (such as ERA5 ``latitude``)."""
    if not isinstance(sel_val, slice) or sel_val.start is None or sel_val.stop is None:
        return sel_val
    if coord.ndim != 1 or coord.size < 2:
        return sel_val
    c0 = float(coord.values[0])
    c1 = float(coord.values[-1])
    s0 = float(sel_val.start)
    s1 = float(sel_val.stop)
    if (c0 > c1 and s0 < s1) or (c0 < c1 and s0 > s1):
        return slice(sel_val.stop, sel_val.start, sel_val.step)
    return sel_val


def open_arco_era5(
    time: Any = None,
    *,
    lat: Any = None,
    lon: Any = None,
    store: Any = ARCO_ERA5_ZARR_URL,
    storage_options: dict[str, Any] | None = None,
    chunks: dict[str, int] | Literal["auto"] | None = None,
) -> xr.Dataset:
    """Open the 4 PI variables from Google Cloud ARCO-ERA5 (or WeatherBench2) Zarr lazily.

    Requires ``xarray``, ``zarr``, and (for ``gs://`` URLs) ``gcsfs``. Anonymous GCS access
    (``token="anon"``) is configured automatically when ``store`` starts with ``"gs://"``.
    """
    xr = _require_xarray()
    opts = storage_options
    if opts is None and isinstance(store, str) and store.startswith("gs://"):
        opts = {"token": "anon"}

    open_kwargs: dict[str, Any] = {"consolidated": None, "chunks": None}
    if opts is not None:
        open_kwargs["storage_options"] = opts

    ds = xr.open_zarr(store, **open_kwargs)

    arco_vars = [v for v in _ARCO_PI_VARIABLES if v in ds.data_vars]
    if arco_vars:
        ds = ds[arco_vars]

    indexers: dict[str, Any] = {}
    if time is not None:
        indexers["valid_time" if "valid_time" in ds.coords else "time"] = time
    for sel_val, long_dim, short_dim in ((lat, "latitude", "lat"), (lon, "longitude", "lon")):
        if sel_val is not None:
            dim = long_dim if long_dim in ds.coords else short_dim
            indexers[dim] = _orient_slice_for_coord(ds.coords[dim], sel_val)
    if indexers:
        ds = ds.sel(indexers)

    if chunks is not None:
        ds = ds.chunk(chunks)

    if "level" in ds.coords:
        u_str = _norm_units(ds["level"].attrs)
        level_units: str | None = None
        if u_str == "hectopascal(hpa)":
            level_units = "hPa"
        elif not u_str:
            inferred = _infer_1d_pressure_coord_scale(ds["level"])
            if inferred is not None:
                level_units = "Pa" if inferred[0] == 1.0 else "hPa"
            elif isinstance(store, str) and store == ARCO_ERA5_ZARR_URL:
                level_units = "hPa"
        if level_units is not None:
            ds = ds.copy()
            ds["level"].attrs = {**ds["level"].attrs, "units": level_units}

    return ds


def _pack_outputs(source: Any, fields: dict[str, _OutputField]) -> list[np.ndarray]:
    return [np.asarray(getattr(source, name), dtype=f.dtype) for name, f in fields.items()]


_DEFAULT_OPTIONS = PotentialIntensityOptions()


def potential_intensity(
    data: xr.Dataset | Sequence[xr.Dataset] | None = None,
    *,
    sst: str | xr.DataArray | None = None,
    msl: str | xr.DataArray | None = None,
    p: str | xr.DataArray | None = None,
    t: str | xr.DataArray | None = None,
    mixing_ratio: str | xr.DataArray | None = None,
    specific_humidity: str | xr.DataArray | None = None,
    options: PotentialIntensityOptions = _DEFAULT_OPTIONS,
    thermo: ThermoConstants = EMANUEL_THERMO,
    diagnostics: bool = False,
    parallel: bool | Literal["auto"] = "auto",
    assume_si_units: bool = False,
) -> xr.Dataset:
    """Compute potential intensity over ``xarray`` DataArrays, a Dataset, or GRIB Datasets.

    Normalizes CF ``attrs["units"]`` (or ``pint-xarray`` quantities, or—when
    ``assume_si_units=True``—metadata-stripped canonical SI arrays) lazily to SI, runs the
    compiled batch engine across eager NumPy or lazy Dask chunks, and returns a CF-1.8
    attributed ``xarray.Dataset``.
    """
    xr = _require_xarray()

    specs: dict[str, Any] = {"sst": sst, "msl": msl, "p": p, "t": t}
    hum_specs: dict[str, Any] = {
        "mixing_ratio": mixing_ratio,
        "specific_humidity": specific_humidity,
    }
    hum_kind: _HumidityKind
    inputs: dict[str, Any]  # sst, msl, p, t, then humidity keyed by its kind
    if data is not None:
        ds_in = _merge_dataset_sequence(data) if isinstance(data, (list, tuple)) else data
        resolved = identify_dataset_variables(
            ds_in, **specs, **hum_specs, assume_si_units=assume_si_units
        )
        hum_kind = resolved["humidity_kind"]
        inputs = {name: resolved[name] for name in specs}
        inputs[hum_kind] = resolved["humidity"]
    else:
        if (mixing_ratio is None) == (specific_humidity is None):
            raise ValueError("Provide exactly one of 'mixing_ratio' or 'specific_humidity'.")
        if any(spec is None for spec in specs.values()):
            raise ValueError(
                "When 'data' is None, 'sst', 'msl', 'p', 't', and humidity must be DataArrays."
            )
        hum_kind = "mixing_ratio" if mixing_ratio is not None else "specific_humidity"
        inputs = {**specs, hum_kind: hum_specs[hum_kind]}
        for arg_name, obj in inputs.items():
            if not isinstance(obj, xr.DataArray):
                raise TypeError(
                    f"When 'data' is None, '{arg_name}' must be an xarray.DataArray, "
                    f"got {type(obj).__name__}."
                )

    _validate_shared_coordinates(tuple(inputs.values()))

    any_pint = any(_da_is_pint(x) for x in inputs.values())
    reg: Any = None
    si: dict[str, Any] = {}
    all_units_verified = True
    for name, da_in in inputs.items():
        kind, target_unit = _SI_TARGETS[name]
        si[name], reg, verified = _normalize_da_to_si(
            da_in, kind, target_unit, name, any_pint, reg, assume_si_units=assume_si_units
        )
        all_units_verified = all_units_verified and verified

    vdim = _identify_vertical_dim(si["sst"], si["msl"], si["p"], si["t"], si[hum_kind])
    for name in ("p", "t", hum_kind):
        _check_single_vertical_chunk(si[name], vdim, name)

    fields = {**_RESULT_FIELDS, **(_DIAGNOSTIC_FIELDS if diagnostics else {})}
    out_dtypes = [field.dtype for field in fields.values()]

    def _ufunc_wrapper(*arrays: np.ndarray) -> tuple[np.ndarray, ...]:
        # ``arrays`` arrive in the order of ``si``, whose keys are the engine's keyword names.
        res = _potential_intensity_impl(
            **dict(zip(si, arrays, strict=True)),
            options=options,
            thermo=thermo,
            diagnostics=diagnostics,
            parallel=parallel,
            _units_verified=all_units_verified,
        )
        arrays_out = _pack_outputs(res, _RESULT_FIELDS)
        if diagnostics and res.diagnostics is not None:
            arrays_out += _pack_outputs(res.diagnostics, _DIAGNOSTIC_FIELDS)
        return tuple(arrays_out)

    outputs = xr.apply_ufunc(
        _ufunc_wrapper,
        *si.values(),
        input_core_dims=[[], [], [vdim], [vdim], [vdim]],
        output_core_dims=[[] for _ in out_dtypes],
        output_dtypes=out_dtypes,
        dask="parallelized",
        vectorize=False,
        keep_attrs="drop_conflicts",
    )

    out_ds = xr.Dataset(dict(zip(fields, outputs, strict=True)))
    for name, field in fields.items():
        out_ds[name].attrs = cf_status_attrs() if name == "status" else field.cf_attrs()

    if diagnostics:
        out_ds["ln_ck_cd"] = xr.DataArray(
            float(np.log(options.ck_cd)),
            attrs={"long_name": "Natural logarithm of exchange coefficient ratio Ck/Cd"},
        )

    if any_pint and reg is not None:
        import pint_xarray  # noqa: F401

        pint_units = {
            name: _PINT_UNITS[field.units]
            for name, field in fields.items()
            if field.units is not None
        }
        out_ds = out_ds.pint.quantify(pint_units, unit_registry=reg)

    return out_ds
