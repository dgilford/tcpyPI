"""xarray Dataset and DataArray interface for potential intensity calculations.

Resolve the five physical fields, convert to SI, then apply the NumPy engine
over one vertical dimension. Field discovery, grid interpretation and unit
conversion live in the three private ``_xarray_*`` modules.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any, Literal, NamedTuple

import numpy as np

from ._inputs import PIInputs, humidity_input
from ._potential_intensity import PotentialIntensityOptions, _solve_pi
from ._xarray_fields import resolve_dataset
from ._xarray_grid import (
    SoundingGrid,
    feature_dimensions,
    sounding_grid,
    vertical_dimension,
)
from ._xarray_units import (
    normalize,
    pressure_scale,
    require_xarray,
    unit_attr,
)
from .constants import EMANUEL_THERMO, ThermoConstants
from .status import cf_status_attrs

if TYPE_CHECKING:
    import xarray as xr

ARCO_ERA5_ZARR_URL: str = "gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"

__all__ = [
    "ARCO_ERA5_ZARR_URL",
    "identify_dataset_variables",
    "open_arco_era5",
    "potential_intensity",
]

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

    if data is None:
        raw, grid = _data_arrays(sst, msl, p, t, mixing_ratio, specific_humidity)
    else:
        ds = _merge_dataset_sequence(data) if isinstance(data, (list, tuple)) else data
        raw, grid = resolve_dataset(
            ds,
            sst=sst,
            msl=msl,
            p=p,
            t=t,
            mixing_ratio=mixing_ratio,
            specific_humidity=specific_humidity,
            assume_si_units=assume_si_units,
        )
    _validate_shared_coordinates(raw.arrays())

    si, registry, verified = normalize(raw, assume_si_units=assume_si_units)
    vertical = vertical_dimension(si, grid)
    for name, da in (("p", si.p), ("t", si.t), (si.humidity_kind, si.humidity)):
        _check_single_vertical_chunk(da, vertical, name)

    return _apply_pi(
        si,
        vertical,
        options,
        thermo,
        diagnostics=diagnostics,
        parallel=parallel,
        units_verified=verified,
        registry=registry,
    )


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

    fields, _ = resolve_dataset(
        ds,
        sst=sst,
        msl=msl,
        p=p,
        t=t,
        mixing_ratio=mixing_ratio,
        specific_humidity=specific_humidity,
        assume_si_units=assume_si_units,
    )
    return fields._asdict()


def _data_arrays(
    sst: Any, msl: Any, p: Any, t: Any, mixing_ratio: Any, specific_humidity: Any
) -> tuple[PIInputs, SoundingGrid]:
    """With explicit arrays, only the grid needs to be inferred."""
    xr = require_xarray()
    kind, humidity = humidity_input(mixing_ratio, specific_humidity)
    fields = PIInputs(sst, msl, p, t, humidity, kind)
    if any(field is None for field in (sst, msl, p, t)):
        raise ValueError(
            "When 'data' is None, 'sst', 'msl', 'p', 't', and humidity must be DataArrays."
        )
    for name, obj in fields.arguments().items():
        if not isinstance(obj, xr.DataArray):
            raise TypeError(
                f"When 'data' is None, '{name}' must be an xarray.DataArray, "
                f"got {type(obj).__name__}."
            )
    surface = set(sst.dims) | set(msl.dims)
    return fields, sounding_grid(t, surface, feature_dimensions(t.coords, t.sizes))


def _apply_pi(
    si: PIInputs,
    vdim: str,
    options: PotentialIntensityOptions,
    thermo: ThermoConstants,
    *,
    diagnostics: bool,
    parallel: bool | Literal["auto"],
    units_verified: bool,
    registry: Any,
) -> Any:
    """Map over columns, passing only each block's data and the solver settings to Dask."""
    xr = require_xarray()
    hum_kind = si.humidity_kind
    fields = {**_RESULT_FIELDS, **(_DIAGNOSTIC_FIELDS if diagnostics else {})}
    out_dtypes = [field.dtype for field in fields.values()]

    def solve_block(*arrays: np.ndarray) -> tuple[np.ndarray, ...]:
        res = _solve_pi(
            PIInputs.from_si(arrays, hum_kind),
            options,
            thermo,
            diagnostics=diagnostics,
            parallel=parallel,
            units_verified=units_verified,
        )
        arrays_out = _pack_outputs(res, _RESULT_FIELDS)
        if diagnostics and res.diagnostics is not None:
            arrays_out += _pack_outputs(res.diagnostics, _DIAGNOSTIC_FIELDS)
        return tuple(arrays_out)

    outputs = xr.apply_ufunc(
        solve_block,
        *si.arrays(),
        input_core_dims=[[], [], [vdim], [vdim], [vdim]],
        output_core_dims=[[] for _ in out_dtypes],
        output_dtypes=out_dtypes,
        dask="parallelized",
        vectorize=False,
        keep_attrs="drop_conflicts",
    )

    return _output_dataset(outputs, fields, options.ck_cd if diagnostics else None, registry)


def _output_dataset(
    outputs: Any, fields: dict[str, _OutputField], ck_cd: float | None, registry: Any
) -> Any:
    xr = require_xarray()
    out_ds = xr.Dataset(dict(zip(fields, outputs, strict=True)))
    for name, field in fields.items():
        out_ds[name].attrs = cf_status_attrs() if name == "status" else field.cf_attrs()

    if ck_cd is not None:
        out_ds["ln_ck_cd"] = xr.DataArray(
            float(np.log(ck_cd)),
            attrs={"long_name": "Natural logarithm of exchange coefficient ratio Ck/Cd"},
        )

    if registry is not None:
        pint_units = {
            name: _PINT_UNITS[field.units]
            for name, field in fields.items()
            if field.units is not None
        }
        out_ds = out_ds.pint.quantify(pint_units, unit_registry=registry)

    return out_ds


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


def _pack_outputs(source: Any, fields: dict[str, _OutputField]) -> list[np.ndarray]:
    return [np.asarray(getattr(source, name), dtype=f.dtype) for name, f in fields.items()]


def _check_single_vertical_chunk(da: Any, vdim: str, name: str) -> None:
    if da.chunks is None:
        return
    chunks = da.chunks[da.get_axis_num(vdim)]
    if len(chunks) > 1:
        raise ValueError(
            f"Vertical dimension {vdim!r} on '{name}' is split across {len(chunks)} "
            f"Dask chunks. Rechunk to a single vertical chunk via `.chunk({{{vdim!r}: -1}})`."
        )


_GRIB_SCALAR_LEVEL_COORDS = ("surface", "meanSea", "heightAboveGround", "entireAtmosphere")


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


_ARCO_PI_VARIABLES = (
    "sea_surface_temperature",
    "mean_sea_level_pressure",
    "temperature",
    "specific_humidity",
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
        u_str = (unit_attr(ds["level"]) or "").strip().lower()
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
