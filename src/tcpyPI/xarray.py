"""xarray Dataset and DataArray interface for potential intensity calculations.

Supports CF-attributed ``xarray.DataArray`` objects (without requiring ``pint``),
metadata-stripped SI ``DataArray`` objects (such as outputs of ``xarray`` arithmetic),
``pint-xarray`` quantified ``DataArray`` objects, multi-Dataset GRIB sequences from
``cfgrib.open_datasets()``, and cloud-native ARCO-ERA5 / WeatherBench2 Zarr stores.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any, Literal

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

_SST_NAMES = frozenset({"sst", "sea_surface_temperature", "tos", "tskinwtr", "wtmp"})
_MSL_NAMES = frozenset(
    {
        "msl",
        "mslp",
        "mean_sea_level_pressure",
        "psl",
        "slp",
        "prmsl",
        "mslet",
        "prmsl_gds0_msl",
    }
)
_EXCLUDED_2D_TEMP_NAMES = frozenset(
    {"t2m", "2m_temperature", "tas", "ts", "skt", "sst", "tos", "tskinwtr", "wtmp"}
)
_AIR_TEMP_NAMES = frozenset(
    {"t", "ta", "tab", "temp", "temperature", "air_temperature", "tk", "tmp", "tmp_gds0_isbl"}
)
_MIXING_RATIO_NAMES = frozenset(
    {
        "mixing_ratio",
        "humidity_mixing_ratio",
        "water_vapor_mixing_ratio",
        "qvapor",
        "mr",
        "rv",
    }
)
_SPECIFIC_HUMIDITY_NAMES = frozenset(
    {"specific_humidity", "hus", "qv", "spfh", "shum", "spfh_gds0_isbl"}
)
_PRESSURE_COORD_NAMES = (
    "pressure_level",
    "isobaricinhpa",
    "isobaric",
    "plev",
    "lev",
    "level",
    "lv_isbl0",
    "p",
    "pres",
    "pressure",
    "pa",
    "pl",
)
_GRIB_SCALAR_LEVEL_COORDS = ("surface", "meanSea", "heightAboveGround", "entireAtmosphere")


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


def _norm_std_name(attrs: dict[str, Any]) -> str | None:
    raw = attrs.get("standard_name")
    if raw is None:
        return None
    s = str(raw).strip()
    if not s or s.lower() == "unknown":
        return None
    return s


def _infer_1d_pressure_coord_scale(da: Any, label: str) -> tuple[float, float] | None:
    """Infer ``hPa`` vs ``Pa`` scale for an un-attributed 1D pressure coordinate."""
    if da.ndim != 1:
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


def _da_has_pressure_units(da: Any, *, allow_1d_coord_inference: bool = False) -> bool:
    if _da_is_pint(da):
        qty = da.variable._data
        return bool(qty.check("[pressure]"))
    units = da.attrs.get("units")
    if units is not None and str(units).strip():
        return cf_unit_is_pressure(str(units))
    if allow_1d_coord_inference:
        return _infer_1d_pressure_coord_scale(da, str(da.name or "p")) is not None
    return False


def _da_has_humidity_ratio_units(da: Any, *, allow_missing: bool = False) -> bool:
    if _da_is_pint(da):
        qty = da.variable._data
        return bool(qty.check("[]"))
    units = da.attrs.get("units")
    if units is None or not str(units).strip():
        return allow_missing
    return cf_unit_is_humidity_ratio(str(units))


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
        drop_c = [c for c in _GRIB_SCALAR_LEVEL_COORDS if c in item.coords and c not in item.dims]
        cleaned.append(item.drop_vars(drop_c) if drop_c else item)
    _validate_shared_coordinates(cleaned)
    return xr.merge(cleaned, compat="no_conflicts", join="exact")


def _validate_shared_coordinates(items: Sequence[Any]) -> None:
    """Ensure shared coordinates (including scalar vs indexed) do not conflict across inputs."""
    xr = _require_xarray()
    coord_sets: list[Any] = []
    scalar_map: dict[str, list[Any]] = {}
    indexed_map: dict[str, list[Any]] = {}
    for item in items:
        drop_c = [c for c in _GRIB_SCALAR_LEVEL_COORDS if c in item.coords and c not in item.dims]
        cleaned = item.drop_vars(drop_c) if drop_c else item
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


def _pick_unique(
    candidates: list[str],
    role: str,
    ds: Any,
    extra_hint: str = "",
) -> str:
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

    # 1. Sea surface temperature (never guess land+ocean skin temp 'ts' or 'skt')
    if sst is not None:
        sst_da = _resolve_explicit(sst, "sst")
    else:
        sst_cands: list[str] = []
        for k, var in ds.data_vars.items():
            name = str(k)
            name_low = name.lower()
            std = _norm_std_name(var.attrs)
            grib_short = str(var.attrs.get("GRIB_shortName", "")).strip().lower()
            if (
                std == "sea_surface_temperature"
                or (
                    name_low in _SST_NAMES
                    and std in (None, "sea_surface_temperature", "surface_temperature")
                )
                or (grib_short in ("sst", "wtmp") and std in (None, "sea_surface_temperature"))
            ):
                sst_cands.append(name)
        sst_da = ds[_pick_unique(sst_cands, "sst", ds, "Pass sst='<var>' explicitly.")]

    # 2. Mean sea-level pressure (never guess 'sp' / 'ps' surface pressure!)
    if msl is not None:
        msl_da = _resolve_explicit(msl, "msl")
    else:
        msl_cands: list[str] = []
        for k, var in ds.data_vars.items():
            name = str(k)
            name_low = name.lower()
            std = _norm_std_name(var.attrs)
            grib_short = str(var.attrs.get("GRIB_shortName", "")).strip().lower()
            if (
                std in ("air_pressure_at_mean_sea_level", "air_pressure_at_sea_level")
                or (
                    name_low in _MSL_NAMES
                    and std in (None, "air_pressure_at_mean_sea_level", "air_pressure_at_sea_level")
                )
                or (
                    grib_short in ("msl", "prmsl", "mslet")
                    and std in (None, "air_pressure_at_mean_sea_level", "air_pressure_at_sea_level")
                )
            ):
                msl_cands.append(name)
        has_sp = any(str(k).lower() in ("sp", "ps") for k in ds.data_vars)
        sp_hint = (
            "Note: surface pressure ('sp'/'ps') is not mean sea-level pressure; "
            "pass msl='<var>' explicitly."
            if has_sp
            else "Pass msl='<var>' explicitly."
        )
        msl_da = ds[_pick_unique(msl_cands, "msl", ds, sp_hint)]

    horiz_dims = set(sst_da.dims) | set(msl_da.dims)

    # 3. 3D air temperature (exclude 2m / surface temperature variables)
    if t is not None:
        t_da = _resolve_explicit(t, "t")
    else:
        t_cands: list[str] = []
        for k, var in ds.data_vars.items():
            name = str(k)
            name_low = name.lower()
            if (
                name_low in _EXCLUDED_2D_TEMP_NAMES
                or not any(d not in horiz_dims for d in var.dims)
                or _is_perturbation_var(var.attrs)
            ):
                continue
            std = _norm_std_name(var.attrs)
            grib_short = str(var.attrs.get("GRIB_shortName", "")).strip().lower()
            if (
                std == "air_temperature"
                or (name_low in _AIR_TEMP_NAMES and std in (None, "air_temperature"))
                or (grib_short in ("t", "tmp") and std in (None, "air_temperature"))
            ):
                t_cands.append(name)
        t_da = ds[_pick_unique(t_cands, "t", ds, "Pass t='<var>' explicitly.")]

    # 4. Humidity: mixing_ratio vs specific_humidity
    humidity_kind: Literal["mixing_ratio", "specific_humidity"]
    if mixing_ratio is not None:
        hum_da = _resolve_explicit(mixing_ratio, "mixing_ratio")
        humidity_kind = "mixing_ratio"
    elif specific_humidity is not None:
        hum_da = _resolve_explicit(specific_humidity, "specific_humidity")
        humidity_kind = "specific_humidity"
    else:
        mr_cands: list[str] = []
        sh_cands: list[str] = []
        for k, var in ds.data_vars.items():
            name = str(k)
            name_low = name.lower()
            if not any(d not in horiz_dims for d in var.dims):
                continue
            std = _norm_std_name(var.attrs)
            grib_cf = str(var.attrs.get("GRIB_cfName", "")).strip()
            grib_short = str(var.attrs.get("GRIB_shortName", "")).strip().lower()
            raw_units = var.attrs.get("units")
            units_str = (
                "" if raw_units is None else " ".join(str(raw_units).strip().lower().split())
            )

            if std == "relative_humidity" or units_str in ("%", "percent", "rh"):
                continue

            # 4a. Consult explicit CF standard_name / GRIB_cfName BEFORE variable-name aliases!
            if std in (
                "humidity_mixing_ratio",
                "water_vapor_mixing_ratio",
            ) and _da_has_humidity_ratio_units(var, allow_missing=assume_si_units):
                mr_cands.append(name)
            elif (
                std == "specific_humidity" or grib_cf == "specific_humidity"
            ) and _da_has_humidity_ratio_units(var, allow_missing=assume_si_units):
                sh_cands.append(name)
            elif (
                std is None
                and name_low in _MIXING_RATIO_NAMES
                and _da_has_humidity_ratio_units(var, allow_missing=assume_si_units)
            ):
                mr_cands.append(name)
            elif (
                std is None
                and name_low in _SPECIFIC_HUMIDITY_NAMES
                and _da_has_humidity_ratio_units(var, allow_missing=assume_si_units)
            ):
                sh_cands.append(name)
            elif (
                std is None
                and grib_short in ("q", "spfh")
                and _da_has_humidity_ratio_units(var, allow_missing=False)
            ):
                if _da_is_pint(var) or units_str in (
                    "kg/kg",
                    "kg kg**-1",
                    "kg kg-1",
                    "kg kg^-1",
                    "1",
                    "dimensionless",
                ):
                    sh_cands.append(name)

        total = len(mr_cands) + len(sh_cands)
        if total == 1:
            if mr_cands:
                hum_da = ds[mr_cands[0]]
                humidity_kind = "mixing_ratio"
            else:
                hum_da = ds[sh_cands[0]]
                humidity_kind = "specific_humidity"
        elif total == 0:
            has_q = any(str(k).lower() == "q" for k in ds.data_vars)
            q_hint = (
                "Variable 'q' lacks unambiguous CF specific_humidity metadata; pass "
                "specific_humidity='q' or mixing_ratio='q' explicitly."
                if has_q
                else "Pass specific_humidity='<var>' or mixing_ratio='<var>' explicitly."
            )
            raise ValueError(
                f"Could not uniquely auto-detect humidity variable in Dataset. {q_hint}"
            )
        else:
            raise ValueError(
                f"Multiple humidity variables found (mixing_ratio={mr_cands!r}, "
                f"specific_humidity={sh_cands!r}); pass one explicitly."
            )

    # 5. Pressure coordinate / 3D pressure variable
    if p is not None:
        p_da = _resolve_explicit(p, "p")
    else:
        extra_dims = [d for d in t_da.dims if d not in sst_da.dims and d not in msl_da.dims]
        p_cands: list[str] = []
        if len(extra_dims) == 1 and extra_dims[0] in ds.coords:
            vdim = str(extra_dims[0])
            allow_infer = assume_si_units and (
                vdim.lower() in _PRESSURE_COORD_NAMES
                or str(ds.coords[vdim].attrs.get("long_name", "")).strip().lower()
                in ("pressure_level", "pressure", "isobaric surface")
            )
            if not _is_perturbation_var(ds.coords[vdim].attrs) and _da_has_pressure_units(
                ds.coords[vdim], allow_1d_coord_inference=allow_infer
            ):
                p_cands.append(vdim)
        if not p_cands:
            by_lower = {str(k).lower(): str(k) for k in list(ds.coords) + list(ds.data_vars)}
            for low_name in _PRESSURE_COORD_NAMES:
                if low_name in by_lower:
                    actual_name = by_lower[low_name]
                    cand_da = ds[actual_name]
                    if _is_perturbation_var(cand_da.attrs):
                        continue
                    if cand_da.ndim == 1 and _da_has_pressure_units(
                        cand_da, allow_1d_coord_inference=assume_si_units
                    ):
                        p_cands.append(actual_name)
                        break
                    if any(d not in horiz_dims for d in cand_da.dims) and (
                        _da_has_pressure_units(cand_da)
                        or (assume_si_units and cand_da.attrs.get("units") is None)
                    ):
                        p_cands.append(actual_name)
                        break
        p_da = ds[_pick_unique(p_cands, "p", ds, "Pass p='<coord_or_var>' explicitly.")]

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
    raw_units = da.attrs.get("units")
    if raw_units is not None and str(raw_units).strip():
        sc, off = resolve_cf_affine_conversion(str(raw_units), kind, name)
        return sc, off, True

    if not assume_si_units:
        resolve_cf_affine_conversion(None, kind, name)

    if name == "p" and kind == "pressure" and da.ndim == 1:
        inferred = _infer_1d_pressure_coord_scale(da, str(da.name or name))
        if inferred is not None:
            return inferred[0], inferred[1], False
        raise ValueError(
            f"1D pressure coordinate '{da.name or name}' has no 'units' attribute and values "
            "outside standard hPa (500..1100) or Pa (50000..115000) surface ranges; "
            "set attrs['units'] explicitly."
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
    if expect_pint:
        if not _da_is_pint(da):
            if not (name == "p" and da.ndim == 1):
                raise TypeError(
                    f"Mixed quantified and unquantified DataArrays: '{name}' must also wrap a "
                    f"pint.Quantity compatible with '{target_unit}'."
                )
            scale, offset, verified = _resolve_da_si_scale_offset(
                da, kind, name, assume_si_units=assume_si_units
            )
            return _scale_offset_preserve_coord_attrs(da, scale, offset), shared_registry, verified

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

    scale, offset, verified = _resolve_da_si_scale_offset(
        da, kind, name, assume_si_units=assume_si_units
    )
    return _scale_offset_preserve_coord_attrs(da, scale, offset), None, verified


def _identify_vertical_dim(sst_da: Any, msl_da: Any, p_da: Any, t_da: Any, hum_da: Any) -> str:
    if p_da.ndim == 1:
        vdim = str(p_da.dims[0])
        if vdim not in t_da.dims or vdim not in hum_da.dims:
            raise ValueError(
                f"Vertical pressure dimension {vdim!r} must appear on both 't' ({t_da.dims}) "
                f"and humidity ({hum_da.dims})."
            )
        return vdim

    horiz_dims = set(sst_da.dims) | set(msl_da.dims)
    shared_prof = [
        d for d in t_da.dims if d in hum_da.dims and d in p_da.dims and d not in horiz_dims
    ]
    if len(shared_prof) == 1:
        return str(shared_prof[0])
    raise ValueError(
        f"Could not uniquely determine vertical dimension from dims: sst={sst_da.dims}, "
        f"msl={msl_da.dims}, p={p_da.dims}, t={t_da.dims}, humidity={hum_da.dims}."
    )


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
    if c0 > c1 and s0 < s1:
        return slice(sel_val.stop, sel_val.start, sel_val.step)
    if c0 < c1 and s0 > s1:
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

    arco_vars = [
        v
        for v in (
            "sea_surface_temperature",
            "mean_sea_level_pressure",
            "temperature",
            "specific_humidity",
        )
        if v in ds.data_vars
    ]
    if arco_vars:
        ds = ds[arco_vars]

    indexers: dict[str, Any] = {}
    if time is not None:
        t_dim = "valid_time" if "valid_time" in ds.coords else "time"
        indexers[t_dim] = time
    if lat is not None:
        lat_dim = "latitude" if "latitude" in ds.coords else "lat"
        indexers[lat_dim] = _orient_slice_for_coord(ds.coords[lat_dim], lat)
    if lon is not None:
        lon_dim = "longitude" if "longitude" in ds.coords else "lon"
        indexers[lon_dim] = _orient_slice_for_coord(ds.coords[lon_dim], lon)
    if indexers:
        ds = ds.sel(indexers)

    if chunks is not None:
        ds = ds.chunk(chunks)

    if "level" in ds.coords:
        raw_u = ds["level"].attrs.get("units")
        u_str = "" if raw_u is None else " ".join(str(raw_u).strip().lower().split())
        if not u_str:
            inferred = _infer_1d_pressure_coord_scale(ds["level"], "level")
            if inferred is not None:
                inferred_unit: str | None = "Pa" if inferred[0] == 1.0 else "hPa"
            elif isinstance(store, str) and store == ARCO_ERA5_ZARR_URL:
                inferred_unit = "hPa"
            else:
                inferred_unit = None
            if inferred_unit is not None:
                ds = ds.copy()
                ds["level"].attrs = {**ds["level"].attrs, "units": inferred_unit}
        elif u_str == "hectopascal(hpa)":
            ds = ds.copy()
            ds["level"].attrs = {**ds["level"].attrs, "units": "hPa"}

    return ds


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

    if data is not None:
        ds_in = _merge_dataset_sequence(data) if isinstance(data, (list, tuple)) else data
        resolved = identify_dataset_variables(
            ds_in,
            sst=sst,
            msl=msl,
            p=p,
            t=t,
            mixing_ratio=mixing_ratio,
            specific_humidity=specific_humidity,
            assume_si_units=assume_si_units,
        )
        sst_da = resolved["sst"]
        msl_da = resolved["msl"]
        p_da = resolved["p"]
        t_da = resolved["t"]
        hum_da = resolved["humidity"]
        hum_kind: Literal["mixing_ratio", "specific_humidity"] = resolved["humidity_kind"]
    else:
        if (mixing_ratio is None) == (specific_humidity is None):
            raise ValueError("Provide exactly one of 'mixing_ratio' or 'specific_humidity'.")
        if sst is None or msl is None or p is None or t is None:
            raise ValueError(
                "When 'data' is None, 'sst', 'msl', 'p', 't', and humidity must be DataArrays."
            )
        hum_arg = mixing_ratio if mixing_ratio is not None else specific_humidity
        hum_kind = "mixing_ratio" if mixing_ratio is not None else "specific_humidity"
        for arg_name, obj in (
            ("sst", sst),
            ("msl", msl),
            ("p", p),
            ("t", t),
            (hum_kind, hum_arg),
        ):
            if not isinstance(obj, xr.DataArray):
                raise TypeError(
                    f"When 'data' is None, '{arg_name}' must be an xarray.DataArray, "
                    f"got {type(obj).__name__}."
                )
        sst_da = sst
        msl_da = msl
        p_da = p
        t_da = t
        hum_da = hum_arg

    _validate_shared_coordinates((sst_da, msl_da, p_da, t_da, hum_da))

    any_pint = any(_da_is_pint(x) for x in (sst_da, msl_da, p_da, t_da, hum_da))
    reg: Any = None
    sst_si, reg, v_sst = _normalize_da_to_si(
        sst_da, "temperature", "K", "sst", any_pint, reg, assume_si_units=assume_si_units
    )
    msl_si, reg, v_msl = _normalize_da_to_si(
        msl_da, "pressure", "Pa", "msl", any_pint, reg, assume_si_units=assume_si_units
    )
    p_si, reg, v_p = _normalize_da_to_si(
        p_da, "pressure", "Pa", "p", any_pint, reg, assume_si_units=assume_si_units
    )
    t_si, reg, v_t = _normalize_da_to_si(
        t_da, "temperature", "K", "t", any_pint, reg, assume_si_units=assume_si_units
    )
    hum_si, reg, v_hum = _normalize_da_to_si(
        hum_da, "humidity_ratio", "kg/kg", hum_kind, any_pint, reg, assume_si_units=assume_si_units
    )
    all_units_verified = v_sst and v_msl and v_p and v_t and v_hum

    vdim = _identify_vertical_dim(sst_si, msl_si, p_si, t_da=t_si, hum_da=hum_si)
    for nm, arr_da in (("p", p_si), ("t", t_si), (hum_kind, hum_si)):
        _check_single_vertical_chunk(arr_da, vdim, nm)

    def _ufunc_wrapper(
        sst_np: np.ndarray,
        msl_np: np.ndarray,
        p_np: np.ndarray,
        t_np: np.ndarray,
        hum_np: np.ndarray,
    ) -> tuple[np.ndarray, ...]:
        kw: dict[str, Any] = {hum_kind: hum_np}
        res = _potential_intensity_impl(
            sst=sst_np,
            msl=msl_np,
            p=p_np,
            t=t_np,
            options=options,
            thermo=thermo,
            diagnostics=diagnostics,
            parallel=parallel,
            _units_verified=all_units_verified,
            **kw,
        )
        base = (
            np.asarray(res.vmax, dtype=np.float64),
            np.asarray(res.pmin, dtype=np.float64),
            np.asarray(res.t_outflow, dtype=np.float64),
            np.asarray(res.p_outflow, dtype=np.float64),
            np.asarray(res.status, dtype=np.uint8),
        )
        if not diagnostics or res.diagnostics is None:
            return base
        d = res.diagnostics
        return (
            *base,
            np.asarray(d.p_rmw, dtype=np.float64),
            np.asarray(d.cape_star, dtype=np.float64),
            np.asarray(d.cape_boundary, dtype=np.float64),
            np.asarray(d.cape_ambient, dtype=np.float64),
            np.asarray(d.efficiency, dtype=np.float64),
            np.asarray(d.disequilibrium, dtype=np.float64),
            np.asarray(d.ln_vmax2, dtype=np.float64),
            np.asarray(d.ln_eff, dtype=np.float64),
            np.asarray(d.ln_diseq, dtype=np.float64),
            np.asarray(d.residual, dtype=np.float64),
            np.asarray(d.evaluations, dtype=np.int32),
            np.asarray(d.multiple_equilibria, dtype=np.bool_),
        )

    out_names = ["vmax", "pmin", "t_outflow", "p_outflow", "status"]
    out_dtypes: list[Any] = [np.float64, np.float64, np.float64, np.float64, np.uint8]
    if diagnostics:
        out_names.extend(
            [
                "p_rmw",
                "cape_star",
                "cape_boundary",
                "cape_ambient",
                "efficiency",
                "disequilibrium",
                "ln_vmax2",
                "ln_eff",
                "ln_diseq",
                "residual",
                "evaluations",
                "multiple_equilibria",
            ]
        )
        out_dtypes.extend([np.float64] * 10 + [np.int32, np.bool_])

    outputs = xr.apply_ufunc(
        _ufunc_wrapper,
        sst_si,
        msl_si,
        p_si,
        t_si,
        hum_si,
        input_core_dims=[[], [], [vdim], [vdim], [vdim]],
        output_core_dims=[[] for _ in out_dtypes],
        output_dtypes=out_dtypes,
        dask="parallelized",
        vectorize=False,
        keep_attrs="drop_conflicts",
    )

    var_map = dict(zip(out_names, outputs, strict=True))
    out_ds = xr.Dataset(var_map)

    cf_meta: dict[str, dict[str, Any]] = {
        "vmax": {
            "units": "m s-1",
            "long_name": "Maximum potential tropical cyclone 10 m wind speed",
        },
        "pmin": {
            "units": "Pa",
            "long_name": "Minimum potential central pressure",
        },
        "t_outflow": {
            "units": "K",
            "long_name": "Outflow temperature",
        },
        "p_outflow": {
            "units": "Pa",
            "long_name": "Outflow level of neutral buoyancy pressure",
        },
        "status": cf_status_attrs(),
        "p_rmw": {
            "units": "Pa",
            "long_name": "Eyewall surface pressure at radius of maximum winds",
        },
        "cape_star": {
            "units": "J kg-1",
            "long_name": "Saturation CAPE at radius of maximum winds",
        },
        "cape_boundary": {
            "units": "J kg-1",
            "long_name": "Boundary-layer CAPE at radius of maximum winds",
        },
        "cape_ambient": {
            "units": "J kg-1",
            "long_name": "Ambient environmental CAPE",
        },
        "efficiency": {
            "units": "1",
            "long_name": "Tropical cyclone thermodynamic Carnot efficiency",
        },
        "disequilibrium": {
            "units": "J kg-1",
            "long_name": "Air-sea thermodynamic disequilibrium",
        },
        "ln_vmax2": {
            "long_name": "Natural logarithm of squared potential intensity ln(vmax^2)",
        },
        "ln_eff": {
            "long_name": "Natural logarithm of tropical cyclone efficiency",
        },
        "ln_diseq": {
            "long_name": "Natural logarithm of thermodynamic disequilibrium",
        },
        "residual": {
            "units": "Pa",
            "long_name": "Eyewall pressure fixed-point residual G(p_rmw) - p_rmw",
        },
        "evaluations": {
            "long_name": "Number of eyewall pressure evaluations",
        },
        "multiple_equilibria": {
            "long_name": "Whether column supports multiple locally stable eyewall equilibria",
        },
    }

    for vname, da_out in out_ds.data_vars.items():
        da_out.attrs = dict(cf_meta.get(str(vname), {}))

    if diagnostics:
        out_ds["ln_ck_cd"] = xr.DataArray(
            float(np.log(options.ck_cd)),
            attrs={"long_name": "Natural logarithm of exchange coefficient ratio Ck/Cd"},
        )

    if any_pint and reg is not None:
        import pint_xarray  # noqa: F401

        pint_unit_map = {
            "vmax": "m / s",
            "pmin": "Pa",
            "t_outflow": "K",
            "p_outflow": "Pa",
            "p_rmw": "Pa",
            "cape_star": "J / kg",
            "cape_boundary": "J / kg",
            "cape_ambient": "J / kg",
            "efficiency": "dimensionless",
            "disequilibrium": "J / kg",
            "residual": "Pa",
        }
        present_units = {k: u for k, u in pint_unit_map.items() if k in out_ds}
        out_ds = out_ds.pint.quantify(present_units, unit_registry=reg)

    return out_ds
