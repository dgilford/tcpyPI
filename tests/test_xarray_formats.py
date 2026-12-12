"""Conversion and alignment of common atmospheric data products."""

from __future__ import annotations

import numpy as np
import pytest

import tcpyPI.xarray as xr_pi
from fixtures import SOUNDING_FIXTURES
from tcpyPI import PotentialIntensityStatus, potential_intensity

xr = pytest.importorskip("xarray")

fx = SOUNDING_FIXTURES["example"]
q_prof = fx.r / (1.0 + fx.r)


@pytest.fixture(scope="module")
def reference_wind():
    return potential_intensity(
        sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, specific_humidity=q_prof
    ).vmax


def test_stripped_metadata_requires_explicit_humidity_and_plausible_si_values(reference_wind):
    ds = xr.Dataset(
        {
            "sst": (("y", "x"), [[fx.sst]]),
            "msl": (("y", "x"), [[fx.msl]]),
            "t": (("y", "x", "level"), fx.t[::-1][None, None, :]),
            "q": (("y", "x", "level"), q_prof[::-1][None, None, :]),
        },
        coords={"level": ("level", (fx.p / 100.0)[::-1])},
    )
    with pytest.raises(ValueError, match="specific_humidity"):
        xr_pi.potential_intensity(ds, assume_si_units=True)

    result = xr_pi.potential_intensity(ds, specific_humidity="q", assume_si_units=True)
    assert np.isclose(result.vmax.item(), reference_wind, rtol=1e-14)

    with pytest.raises(ValueError, match="Celsius"):
        xr_pi.potential_intensity(
            ds.assign(sst=ds["sst"] - 273.15),
            specific_humidity="q",
            assume_si_units=True,
        )


def test_dry_g_per_kg_requires_units_after_arithmetic():
    dry = xr.Dataset(
        {
            "sst": ("x", [280.0], {"units": "K"}),
            "msl": ("x", [101_000.0], {"units": "Pa"}),
            "t": (("x", "level"), fx.t[None, :], {"units": "K"}),
            "q": (("x", "level"), np.minimum(fx.r * 1000.0, 0.85)[None, :], {"units": "g/kg"}),
        },
        coords={"level": ("level", fx.p / 100.0, {"units": "hPa"})},
    )
    stripped = dry.copy(deep=True)
    stripped["q"].attrs.clear()
    with pytest.raises(ValueError, match="assume_si_units=True"):
        xr_pi.potential_intensity(stripped, mixing_ratio="q")
    with xr.set_options(keep_attrs=False):
        with pytest.raises(ValueError, match="assume_si_units=True"):
            xr_pi.potential_intensity(dry * 1.0, mixing_ratio="q")


@pytest.mark.parametrize("n_sites", [1, 2])
def test_unitless_msl_is_a_surface_field_even_if_one_dimensional(n_sites, reference_wind):
    ds = xr.Dataset(
        {
            "sst": (("site",), np.full(n_sites, fx.sst), {"units": "K"}),
            "msl": (("site",), np.full(n_sites, fx.msl)),
            "t": (
                ("site", "p"),
                np.broadcast_to(fx.t, (n_sites, fx.p.size)).copy(),
                {"units": "K"},
            ),
            "q": (
                ("site", "p"),
                np.broadcast_to(q_prof, (n_sites, fx.p.size)).copy(),
                {"units": "kg/kg", "standard_name": "specific_humidity"},
            ),
        },
        coords={"p": ("p", fx.p, {"units": "Pa"})},
    )
    result = xr_pi.potential_intensity(ds, assume_si_units=True)
    assert np.allclose(result.vmax.values, reference_wind, rtol=1e-14)


def test_cds_beta_accepts_unknown_sst_standard_name(reference_wind):
    ds = xr.Dataset(
        {
            "sst": (("valid_time", "lat"), [[fx.sst]], {"units": "K", "standard_name": "unknown"}),
            "msl": (("valid_time", "lat"), [[fx.msl]], {"units": "Pa"}),
            "t": (("valid_time", "pressure_level", "lat"), fx.t[None, :, None], {"units": "K"}),
            "q": (
                ("valid_time", "pressure_level", "lat"),
                q_prof[None, :, None],
                {"units": "kg kg**-1", "standard_name": "specific_humidity"},
            ),
        },
        coords={"pressure_level": ("pressure_level", fx.p / 100.0, {"units": "hPa"})},
    )
    assert np.isclose(xr_pi.potential_intensity(ds).vmax.item(), reference_wind, rtol=1e-14)


@pytest.fixture
def grib_fields():
    """cfgrib returns separate datasets with distinct scalar vertical coordinates."""
    surface = xr.Dataset(
        {
            "sst": (
                ("lat",),
                [fx.sst],
                {"units": "K", "standard_name": "unknown", "GRIB_shortName": "sst"},
            )
        },
        coords={"lat": [20.0], "surface": 0.0},
    )
    msl = xr.Dataset(
        {"msl": (("lat",), [fx.msl], {"units": "Pa", "GRIB_shortName": "msl"})},
        coords={"lat": [20.0], "meanSea": 0.0},
    )
    levels = xr.Dataset(
        {
            "t": (("isobaricInhPa", "lat"), fx.t[:, None], {"units": "K"}),
            "q": (
                ("isobaricInhPa", "lat"),
                q_prof[:, None],
                {"units": "kg kg**-1", "GRIB_shortName": "q"},
            ),
        },
        coords={"lat": [20.0], "isobaricInhPa": ("isobaricInhPa", fx.p / 100.0, {"units": "hPa"})},
    )
    return surface, msl, levels


def _grib_dataarray_kwargs(ds_sst, ds_msl, ds_pl):
    """Explicit-DataArray arguments taken from cfgrib-style surface and pressure-level Datasets."""
    return {
        "sst": ds_sst["sst"],
        "msl": ds_msl["msl"],
        "p": ds_pl.coords["isobaricInhPa"],
        "t": ds_pl["t"],
        "specific_humidity": ds_pl["q"],
    }


def test_grib_merges_surface_and_isobaric_levels(grib_fields, reference_wind):
    result = xr_pi.potential_intensity(list(grib_fields))
    assert np.isclose(result.vmax.item(), reference_wind, rtol=1e-14)


@pytest.mark.parametrize("as_arrays", [False, True])
def test_grib_ignores_only_scalar_level_labels(grib_fields, reference_wind, as_arrays):
    surface, msl, levels = grib_fields

    def solve(sst, pressure):
        if as_arrays:
            return xr_pi.potential_intensity(**_grib_dataarray_kwargs(sst, pressure, levels))
        return xr_pi.potential_intensity([sst, pressure, levels])

    result = solve(
        surface.assign_coords(heightAboveGround=0.0),
        msl.assign_coords(heightAboveGround=10.0),
    )
    assert np.isclose(result.vmax.item(), reference_wind, rtol=1e-14)
    with pytest.raises(xr.MergeError, match="heightAboveGround"):
        solve(
            surface.assign_coords(heightAboveGround=("lat", [0.0])),
            msl.assign_coords(heightAboveGround=("lat", [10.0])),
        )


def test_grib_rejects_conflicting_variables_and_dates(grib_fields):
    surface, msl, levels = grib_fields
    surface_day1 = surface.assign_coords(time=np.datetime64("2024-09-10"))
    msl_day1 = msl.assign_coords(time=np.datetime64("2024-09-10"))
    levels_day2 = levels.assign_coords(time=np.datetime64("2024-09-11"))
    with pytest.raises(xr.MergeError, match="time"):
        xr_pi.potential_intensity([surface_day1, msl_day1, levels_day2])
    with pytest.raises(xr.MergeError, match="t"):
        xr_pi.potential_intensity([surface, msl, levels, levels.assign(t=levels["t"] + 2.0)])
    with pytest.raises(xr.MergeError, match="time"):
        xr_pi.potential_intensity(**_grib_dataarray_kwargs(surface_day1, msl_day1, levels_day2))


@pytest.fixture
def grib_surface_times():
    times_sep = np.array(["2024-09-10", "2024-09-11"], dtype="datetime64[D]")
    return xr.Dataset(
        {
            "sst": (("time", "lat"), [[fx.sst], [fx.sst]], {"units": "K"}),
            "msl": (("time", "lat"), [[fx.msl], [fx.msl]], {"units": "Pa"}),
        },
        coords={"time": times_sep, "lat": [20.0]},
    )


def test_grib_broadcast_over_time_requires_dropping_the_scalar_date(
    grib_fields, grib_surface_times, reference_wind
):
    _, _, levels = grib_fields
    surface = grib_surface_times
    other_date = levels.assign_coords(time=np.datetime64("2024-11-04"))
    for datasets in ([surface, other_date], [other_date, surface]):
        with pytest.raises(xr.MergeError, match="time"):
            xr_pi.potential_intensity(datasets)
    with pytest.raises(xr.MergeError, match="time"):
        xr_pi.potential_intensity(**_grib_dataarray_kwargs(surface, surface, other_date))
    profiles = other_date.drop_vars("time")
    result = xr_pi.potential_intensity(**_grib_dataarray_kwargs(surface, surface, profiles))
    assert result.vmax.shape == (2, 1)
    assert np.allclose(result.vmax.values, reference_wind, rtol=1e-14)


def test_grib_singleton_time_index_accepts_only_the_same_date(
    grib_fields, grib_surface_times, reference_wind
):
    _, _, levels = grib_fields
    surface = grib_surface_times.isel(time=[0])
    same_date = levels.assign_coords(time=np.datetime64("2024-09-10"))
    for datasets in ([surface, same_date], [same_date, surface]):
        result = xr_pi.potential_intensity(datasets)
        assert result.vmax.shape == (1, 1)
        assert np.isclose(result.vmax.item(), reference_wind, rtol=1e-14)
    explicit = xr_pi.potential_intensity(**_grib_dataarray_kwargs(surface, surface, same_date))
    assert explicit.vmax.shape == (1, 1)
    assert np.isclose(explicit.vmax.item(), reference_wind, rtol=1e-14)
    other_date = levels.assign_coords(time=np.datetime64("2024-11-04"))
    with pytest.raises(xr.MergeError, match="time"):
        xr_pi.potential_intensity([surface, other_date])
    with pytest.raises(xr.MergeError, match="time"):
        xr_pi.potential_intensity(**_grib_dataarray_kwargs(surface, surface, other_date))


@pytest.mark.parametrize(
    "names, level, p_units, sst_units, q_units",
    [
        pytest.param(("TSKINWTR", "SLP", "T", "QV"), "lev", "hPa", "K", "kg kg-1", id="MERRA-2"),
        pytest.param(("tos", "psl", "ta", "hus"), "plev", "Pa", "degC", "1", id="CMIP6"),
        pytest.param(("WTMP", "PRMSL", "TMP", "SPFH"), "lv_ISBL0", "Pa", "K", "kg/kg", id="GFS"),
    ],
)
def test_product_aliases_and_units(names, level, p_units, sst_units, q_units, reference_wind):
    sst, msl, t, q = names
    pressure = fx.p / 100.0 if p_units == "hPa" else fx.p
    surface = fx.sst - 273.15 if sst_units == "degC" else fx.sst
    msl_attrs = {"units": "Pa"}
    if msl == "SLP":
        msl_attrs["standard_name"] = "air_pressure_at_sea_level"
    ds = xr.Dataset(
        {
            sst: ("lat", [surface], {"units": sst_units}),
            msl: ("lat", [fx.msl], msl_attrs),
            t: ((level, "lat"), fx.t[:, None], {"units": "K"}),
            q: ((level, "lat"), q_prof[:, None], {"units": q_units}),
        },
        coords={level: (level, pressure, {"units": p_units})},
    )
    assert np.isclose(xr_pi.potential_intensity(ds).vmax.item(), reference_wind, rtol=1e-14)


def test_wrf_uses_qvapor_as_mixing_ratio_and_total_pressure():
    ref_mr = potential_intensity(sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r)
    ds = xr.Dataset(
        {
            "SST": (("south_north",), [fx.sst], {"units": "K"}),
            "slp": (("south_north",), [fx.msl / 100.0], {"units": "hPa"}),
            "tk": (("bottom_top", "south_north"), fx.t[:, None], {"units": "K"}),
            "QVAPOR": (("bottom_top", "south_north"), fx.r[:, None], {"units": "kg kg-1"}),
            "pressure": (("bottom_top", "south_north"), (fx.p / 100.0)[:, None], {"units": "hPa"}),
        }
    )
    assert np.isclose(xr_pi.potential_intensity(ds).vmax.item(), ref_mr.vmax, rtol=1e-14)


def test_raw_wrf_perturbation_fields_are_not_absolute():
    ds = xr.Dataset(
        {
            "SST": (("south_north",), [fx.sst], {"units": "K"}),
            "slp": (("south_north",), [fx.msl / 100.0], {"units": "hPa"}),
            "T": (
                ("bottom_top", "south_north"),
                (fx.t - 300.0)[:, None],
                {"units": "K", "description": "perturbation potential temperature theta-t0"},
            ),
            "P": (
                ("bottom_top", "south_north"),
                np.full((fx.p.size, 1), 500.0),
                {"units": "Pa", "description": "perturbation pressure"},
            ),
            "QVAPOR": (("bottom_top", "south_north"), fx.r[:, None], {"units": "kg kg-1"}),
        }
    )
    with pytest.raises(ValueError, match="Could not uniquely identify"):
        xr_pi.potential_intensity(ds)


@pytest.mark.parametrize("hum_name", ["mr", "vap", "q"])
def test_cf_specific_humidity_precedes_aliases_in_g_per_kg(hum_name, reference_wind):
    ds = xr.Dataset(
        {
            "sst": (("lat",), [fx.sst], {"units": "K"}),
            "msl": (("lat",), [fx.msl], {"units": "Pa"}),
            "t": (("p", "lat"), fx.t[:, None], {"units": "K"}),
            hum_name: (
                ("p", "lat"),
                (q_prof * 1000.0)[:, None],
                {"units": "g/kg", "standard_name": "specific_humidity"},
            ),
        },
        coords={"p": ("p", fx.p, {"units": "Pa"})},
    )
    auto = xr_pi.potential_intensity(ds)
    explicit = xr_pi.potential_intensity(ds, specific_humidity=hum_name)
    assert np.isclose(auto.vmax.item(), reference_wind, rtol=1e-14)
    assert np.isclose(
        auto.vmax.item(),
        explicit.vmax.item(),
        rtol=1e-15,
    )


def test_corrupt_specific_humidity_affects_only_one_column(reference_wind):
    q_2col = np.stack([q_prof, q_prof], axis=0)
    q_2col[1, 5] = 1.01
    ds = xr.Dataset(
        {
            "sst": (("col",), [fx.sst, fx.sst], {"units": "K"}),
            "msl": (("col",), [fx.msl, fx.msl], {"units": "Pa"}),
            "t": (("col", "p"), np.stack([fx.t, fx.t], axis=0), {"units": "K"}),
            "q": (
                ("col", "p"),
                q_2col,
                {"units": "kg/kg", "standard_name": "specific_humidity"},
            ),
        },
        coords={"p": ("p", fx.p, {"units": "Pa"})},
    )
    result = xr_pi.potential_intensity(ds)
    assert list(result["status"].values) == [
        int(PotentialIntensityStatus.OK),
        int(PotentialIntensityStatus.UNPHYSICAL_INPUT),
    ]
    assert np.isclose(float(result.vmax.values[0]), reference_wind, rtol=1e-14)
    assert np.isnan(float(result.vmax.values[1]))


def _arco_sounding(levels, units):
    """ERA5 fields on selected pressure levels, optionally missing pressure metadata."""
    attrs = {"long_name": "pressure_level"}
    if units is not None:
        attrs["units"] = units
    pressure = fx.p[levels] / 100.0 if units == "Hectopascal(hPa)" else fx.p[levels]
    return xr.Dataset(
        {
            "sea_surface_temperature": ((), fx.sst, {"units": "K"}),
            "mean_sea_level_pressure": ((), fx.msl, {"units": "Pa"}),
            "temperature": ("level", fx.t[levels], {"units": "K"}),
            "specific_humidity": ("level", q_prof[levels], {"units": "kg kg**-1"}),
            "geopotential": ((), 0.0),
        },
        coords={"level": ("level", pressure, attrs)},
    )


@pytest.mark.parametrize("local", [False, True], ids=["cloud-hPa", "local-Pa"])
def test_arco_subsets_descending_latitude_and_normalizes_pressure(
    monkeypatch, tmp_path, reference_wind, local
):
    captured = {}

    def open_zarr(store, **kwargs):
        captured.update(kwargs)
        sounding = _arco_sounding(slice(None, None, -1), "Pa" if local else "Hectopascal(hPa)")
        return sounding.expand_dims(
            time=np.array(["2024-09-09", "2024-09-10"], dtype="datetime64[D]"),
            latitude=[40.0, 30.0, 20.0, 10.0],
            longitude=[260.0, 270.0],
        ).transpose("time", "level", "latitude", "longitude")

    monkeypatch.setattr(xr, "open_zarr", open_zarr)
    kwargs = {"store": tmp_path} if local else {}
    subset = xr_pi.open_arco_era5(
        time="2024-09-10", lat=slice(15.0, 35.0), lon=slice(255.0, 265.0), **kwargs
    )
    if not local:
        assert captured["storage_options"] == {"token": "anon"}
    assert "geopotential" not in subset.data_vars
    assert list(subset.latitude.values) == [30.0, 20.0]
    assert list(subset.longitude.values) == [260.0]
    assert subset.level.attrs["units"] == ("Pa" if local else "hPa")
    assert np.allclose(xr_pi.potential_intensity(subset).vmax.values, reference_wind, rtol=1e-14)


@pytest.mark.parametrize("units", ["Pa", None])
def test_arco_upper_air_subset_needs_explicit_pressure_units(monkeypatch, tmp_path, units):
    def open_zarr(store, **kwargs):
        return (
            _arco_sounding(fx.p <= 45_000.0, units)
            .expand_dims(latitude=[20.0], longitude=[260.0])
            .transpose("level", "latitude", "longitude")
        )

    monkeypatch.setattr(xr, "open_zarr", open_zarr)
    ds = xr_pi.open_arco_era5(store=tmp_path)
    if units is None:
        assert "units" not in ds.level.attrs
        with pytest.raises(ValueError, match="units|Could not uniquely identify 'p'"):
            xr_pi.potential_intensity(ds)
        return
    result = xr_pi.potential_intensity(ds)
    assert result.status.item() == PotentialIntensityStatus.OK_TOP_TRUNCATED
    assert np.isclose(result.vmax.item(), 173.64, atol=0.05)
