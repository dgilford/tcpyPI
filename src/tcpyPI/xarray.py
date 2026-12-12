"""xarray Dataset and DataArray interface for potential intensity calculations.

Supports CF-attributed ``xarray.DataArray`` objects (without requiring ``pint``),
metadata-stripped SI ``DataArray`` objects (such as outputs of ``xarray`` arithmetic),
``pint-xarray`` quantified ``DataArray`` objects, multi-Dataset GRIB sequences from
``cfgrib.open_datasets()``, and cloud-native ARCO-ERA5 / WeatherBench2 Zarr stores.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any, Literal, NamedTuple

import numpy as np

from ._inputs import PIInputs
from ._potential_intensity import PotentialIntensityOptions, _solve_pi
from ._xarray_grid import (
    SoundingGrid,
    attr_text,
    describes_surface,
    feature_dimensions,
    holds_nominal_levels,
    sounding_grid,
    standard_name,
    vertical_dimension,
)
from ._xarray_units import (
    has_pressure_units,
    is_quantified,
    normalize,
    pressure_scale,
    require_xarray,
    unit_attr,
)
from .constants import EMANUEL_THERMO, ThermoConstants
from .status import cf_status_attrs
from .units import as_float_array, cf_unit_is_humidity_ratio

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
# Pressure coordinate / variable names (lower-cased) in fallback search order.
_PRESSURE_COORD_NAMES = (
    *"pressure_level isobaricinhpa isobaric plev lev level lv_isbl0".split(),
    *"p pres pressure pa pl pmid".split(),
)
_PRESSURE_LONG_NAMES = ("pressure_level", "pressure", "isobaric surface")
_GRIB_SCALAR_LEVEL_COORDS = ("surface", "meanSea", "heightAboveGround", "entireAtmosphere")
_ARCO_PI_VARIABLES = (
    "sea_surface_temperature",
    "mean_sea_level_pressure",
    "temperature",
    "specific_humidity",
)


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


def _norm_units(attrs: dict[str, Any]) -> str:
    """Return ``attrs["units"]`` lower-cased with collapsed whitespace (``""`` if absent)."""
    raw = attrs.get("units")
    return "" if raw is None else " ".join(str(raw).strip().lower().split())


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


def _drop_grib_scalar_coords(item: Any) -> Any:
    drop_c = [c for c in _GRIB_SCALAR_LEVEL_COORDS if c in item.coords and c not in item.dims]
    return item.drop_vars(drop_c) if drop_c else item


def _merge_dataset_sequence(datasets: Sequence[Any]) -> Any:
    """Merge a sequence of Datasets (e.g. ``cfgrib.open_datasets('era5.grib')``)."""
    xr = require_xarray()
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
    xr = require_xarray()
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
    std = standard_name(var.attrs)
    if std is not None:
        matches = std in rule.cf_names or (name_low in rule.names and std in rule.alias_cf_names)
    else:
        grib_short = attr_text(var.attrs, "GRIB_shortName").lower()
        matches = name_low in rule.names or grib_short in rule.grib_short_names
    if not matches or not rule.profile:
        return matches
    if _is_perturbation_var(var.attrs):
        return False
    axes = sounding_grid(var, horiz_dims, set())
    return any(
        var.sizes[d] >= 2
        and (d in axes.declared or d not in var.coords or var.coords[d].dtype.kind in "iuf")
        for d in axes.candidates
    )


def _classify_humidity(name: str, var: Any, assume_si_units: bool) -> _HumidityKind | None:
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
) -> tuple[str, _HumidityKind]:
    """Return the single humidity profile on this grid."""
    found: list[tuple[str, _HumidityKind]] = []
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


def _pressure_candidates(ds: Any, axes: SoundingGrid, assume_si_units: bool) -> list[str]:
    """Rank the level coordinate, CF pressure fields and name aliases on the sounding grid.

    A CF pressure index identifies an isobaric grid. Otherwise declared air-pressure fields
    take precedence over aliases on a known vertical. With the vertical open, retain every
    viable alternative so the caller can disambiguate.
    """
    vertical = axes.candidates
    if not vertical:
        return []
    axis = vertical[0] if len(vertical) == 1 else None
    bounds = _bounds_variable_names(ds)
    fields: list[str] = []
    aliases: list[str] = []
    index_pressure: str | None = None

    for key, var in ds.variables.items():
        name = str(key)
        is_index = key == axis
        std = (standard_name(var.attrs) or "").lower()
        is_field = std == "air_pressure"
        is_alias = name.lower() in _PRESSURE_COORD_NAMES
        if not (is_index or is_field or is_alias) or key in bounds:
            continue
        if not axes.accepts(var):
            continue
        da = ds[key]
        if (std and not is_field) or describes_surface(var.attrs):
            continue
        if _is_perturbation_var(var.attrs) or holds_nominal_levels(da):
            continue
        if var.ndim == 1 and axes.conflict(var.dims[0]) is not None:
            continue
        # A CF declaration identifies the field independently of its units. Let the
        # normalizer convert (or reject) them before an alias can hide the real pressure.
        if is_field:
            if is_index:
                return [name]
            if var.ndim == 1 or all(d in var.dims for d in vertical):
                fields.append(name)
                continue

        known_name = is_alias or attr_text(var.attrs, "long_name").lower() in _PRESSURE_LONG_NAMES
        if not has_pressure_units(da):
            if not assume_si_units or unit_attr(da) is not None or is_quantified(da):
                continue
            if var.ndim == 1 and not (known_name and pressure_scale(da) is not None):
                continue
        if is_index:
            index_pressure = name
        elif is_alias:
            aliases.append(name)

    if axis is not None:
        if fields:
            return fields
        if index_pressure is not None:
            return [index_pressure]
        if aliases:
            # Preserve the documented alias order; names with the same spelling ignoring
            # case have equal priority.
            first = min(_PRESSURE_COORD_NAMES.index(n.lower()) for n in aliases)
            return [n for n in aliases if n.lower() == _PRESSURE_COORD_NAMES[first]]
    return fields + aliases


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
    specs = {"sst": sst, "msl": msl, "p": p, "t": t}
    fields, _ = _resolve_dataset(ds, specs, mixing_ratio, specific_humidity, assume_si_units)
    return fields


def _resolve_dataset(
    ds: Any, specs: dict[str, Any], mixing_ratio: Any, specific_humidity: Any, assume_si_units: bool
) -> tuple[dict[str, Any], SoundingGrid]:
    xr = require_xarray()
    if not isinstance(ds, xr.Dataset):
        raise TypeError(f"'data' must be an xarray.Dataset or None, got {type(ds).__name__}.")
    if mixing_ratio is not None and specific_humidity is not None:
        raise ValueError("Provide at most one of 'mixing_ratio' or 'specific_humidity'.")

    # NetCDF feature identifiers may be decoded as data variables. Scope them by their
    # dimensions in the same way as identifiers already attached as coordinates.
    ids = [name for name, var in ds.data_vars.items() if attr_text(var.attrs, "cf_role")]
    if ids:
        ds = ds.set_coords(ids)
    column_dims = feature_dimensions(ds.variables, ds.sizes, attr_text(ds.attrs, "featureType"))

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
    sst_da = _resolve_field(specs["sst"], "sst", set(), "Pass sst='<var>' explicitly.")
    msl_da = _resolve_field(specs["msl"], "msl", set(), msl_hint)
    horiz_dims = set(sst_da.dims) | set(msl_da.dims)
    excluded = horiz_dims | column_dims
    hint = "Pass t='<var>' explicitly."
    if column_dims:
        hint += " Separate observations belonging to different features before solving a sounding."
    t_da = _resolve_field(specs["t"], "t", excluded, hint)

    axes = sounding_grid(t_da, horiz_dims, column_dims)
    humidity_kind: _HumidityKind
    if mixing_ratio is not None:
        hum_da = _resolve_explicit(mixing_ratio, "mixing_ratio")
        humidity_kind = "mixing_ratio"
    elif specific_humidity is not None:
        hum_da = _resolve_explicit(specific_humidity, "specific_humidity")
        humidity_kind = "specific_humidity"
    else:
        hum_name, humidity_kind = _detect_humidity(ds, axes, assume_si_units)
        hum_da = ds[hum_name]

    if specs["p"] is not None:
        p_da = _resolve_explicit(specs["p"], "p")
    else:
        extra_dims = axes.candidates
        p_cands = _pressure_candidates(ds, axes, assume_si_units)
        p_hint = "Pass p='<coord_or_var>' explicitly."
        if not extra_dims:
            p_hint = f"The dimensions {t_da.dims!r} of 't' cannot be the vertical dimension."
        elif any(d in ds.coords and holds_nominal_levels(ds[d]) for d in extra_dims):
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
    }, axes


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
    xr = require_xarray()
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
            inferred = pressure_scale(ds["level"])
            if inferred is not None:
                level_units = "Pa" if inferred == 1.0 else "hPa"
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
    attributed ``xarray.Dataset``. Separate CF ragged observations into individual profiles
    before calling. A common vertical axis on an array of independent profiles is supported.

    With both Dask and Pint, use ``(result,) = dask.compute(lazy_result)`` to compute
    the mixed dataset of quantified physical variables and plain status flags.
    """
    xr = require_xarray()

    specs: dict[str, Any] = {"sst": sst, "msl": msl, "p": p, "t": t}
    hum_kind: _HumidityKind
    inputs: dict[str, Any]  # sst, msl, p, t, then humidity keyed by its kind
    if data is not None:
        ds_in = _merge_dataset_sequence(data) if isinstance(data, (list, tuple)) else data
        resolved, axes = _resolve_dataset(
            ds_in, specs, mixing_ratio, specific_humidity, assume_si_units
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
        inputs = {
            **specs,
            hum_kind: mixing_ratio if mixing_ratio is not None else specific_humidity,
        }
        for arg_name, obj in inputs.items():
            if not isinstance(obj, xr.DataArray):
                raise TypeError(
                    f"When 'data' is None, '{arg_name}' must be an xarray.DataArray, "
                    f"got {type(obj).__name__}."
                )

        temp = inputs["t"]
        columns = set(inputs["sst"].dims) | set(inputs["msl"].dims)
        axes = sounding_grid(temp, columns, feature_dimensions(temp.coords, temp.sizes))

    _validate_shared_coordinates(tuple(inputs.values()))

    raw = PIInputs(
        inputs["sst"], inputs["msl"], inputs["p"], inputs["t"], inputs[hum_kind], hum_kind
    )
    si, reg, all_units_verified = normalize(raw, assume_si_units=assume_si_units)
    vdim = vertical_dimension(si, axes)
    for name, da in (("p", si.p), ("t", si.t), (hum_kind, si.humidity)):
        _check_single_vertical_chunk(da, vdim, name)

    fields = {**_RESULT_FIELDS, **(_DIAGNOSTIC_FIELDS if diagnostics else {})}
    out_dtypes = [field.dtype for field in fields.values()]

    def _ufunc_wrapper(*arrays: np.ndarray) -> tuple[np.ndarray, ...]:
        sst_block, msl_block, p_block, t_block, humidity_block = map(as_float_array, arrays)
        block = PIInputs(sst_block, msl_block, p_block, t_block, humidity_block, hum_kind)
        res = _solve_pi(
            block,
            options,
            thermo,
            diagnostics=diagnostics,
            parallel=parallel,
            units_verified=all_units_verified,
        )
        arrays_out = _pack_outputs(res, _RESULT_FIELDS)
        if diagnostics and res.diagnostics is not None:
            arrays_out += _pack_outputs(res.diagnostics, _DIAGNOSTIC_FIELDS)
        return tuple(arrays_out)

    outputs = xr.apply_ufunc(
        _ufunc_wrapper,
        si.sst,
        si.msl,
        si.p,
        si.t,
        si.humidity,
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

    if reg is not None:
        pint_units = {
            name: _PINT_UNITS[field.units]
            for name, field in fields.items()
            if field.units is not None
        }
        out_ds = out_ds.pint.quantify(pint_units, unit_registry=reg)

    return out_ds
