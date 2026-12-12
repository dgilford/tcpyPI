"""Tests for independent lazy Pint, xarray, Dask, and pint-xarray integrations."""

from __future__ import annotations

import importlib.util
import sys

import numpy as np
import pytest

import tcpyPI
from fixtures import SOUNDING_FIXTURES
from tcpyPI import (
    PotentialIntensityOptions,
    PotentialIntensityStatus,
    lift_parcel,
    potential_intensity,
)


def _grib_dataarray_kwargs(ds_sst, ds_msl, ds_pl):
    """Explicit-DataArray arguments taken from cfgrib-style surface and pressure-level Datasets."""
    return {
        "sst": ds_sst["sst"],
        "msl": ds_msl["msl"],
        "p": ds_pl.coords["isobaricInhPa"],
        "t": ds_pl["t"],
        "specific_humidity": ds_pl["q"],
    }


def test_top_level_import_does_not_eagerly_import_xarray_or_pint():
    code = (
        "import sys, tcpyPI; "
        "assert 'xarray' not in sys.modules; "
        "assert 'pint_xarray' not in sys.modules"
    )
    import subprocess

    subprocess.run([sys.executable, "-c", code], check=True)


@pytest.mark.parametrize("quantified", [False, True])
def test_eager_pi_preserves_masked_dask_observations(quantified):
    da = pytest.importorskip("dask.array")
    fx = SOUNDING_FIXTURES["example"]
    sst = da.from_array(np.ma.array([fx.sst, fx.sst], mask=[True, False]), chunks=1)
    inputs = dict(sst=sst, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r)
    if quantified:
        ureg = pytest.importorskip("pint").UnitRegistry()
        units = dict(sst="K", msl="Pa", p="Pa", t="K", mixing_ratio="kg/kg")
        inputs = {k: ureg.Quantity(value, units[k]) for k, value in inputs.items()}

    result = potential_intensity(**inputs)
    assert list(result.status) == [
        PotentialIntensityStatus.MISSING_SST,
        PotentialIntensityStatus.OK,
    ]
    wind = result.vmax.magnitude if quantified else result.vmax
    assert np.isnan(wind[0]) and np.isfinite(wind[1])


def test_pint_converts_low_precision_inputs_and_options_in_float64():
    ureg = pytest.importorskip("pint").UnitRegistry()
    fx = SOUNDING_FIXTURES["example"]
    warm = np.nextafter(np.float32(30), np.float32(31))
    options = PotentialIntensityOptions(sst_min=ureg.Quantity(np.float32(30), "degC"))
    assert options.sst_min == 303.15
    result = potential_intensity(
        sst=ureg.Quantity(np.array([30, warm], dtype="f4"), "degC"),
        msl=ureg.Quantity(np.full(2, 1010, dtype="f2"), "hPa"),
        p=ureg.Quantity(fx.p, "Pa"),
        t=ureg.Quantity(fx.t, "K"),
        mixing_ratio=ureg.Quantity(fx.r, "kg/kg"),
        options=options,
    )
    assert list(result.status) == [PotentialIntensityStatus.COLD_SST, PotentialIntensityStatus.OK]


def test_pint_quantities_without_xarray():
    pint = pytest.importorskip("pint")
    ureg = pint.UnitRegistry()
    fx = SOUNDING_FIXTURES["example"]

    res_si = potential_intensity(
        sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r, diagnostics=True
    )

    # Pass degC, hPa, and g/kg wrapped in caller's own custom UnitRegistry!
    res_pint = potential_intensity(
        sst=ureg.Quantity(fx.sst - 273.15, "degC"),
        msl=ureg.Quantity(fx.msl / 100.0, "hPa"),
        p=ureg.Quantity(fx.p / 100.0, "millibar"),
        t=ureg.Quantity(fx.t - 273.15, "degC"),
        mixing_ratio=ureg.Quantity(fx.r * 1000.0, "g / kg"),
        options=PotentialIntensityOptions(p_top=ureg.Quantity(50.0, "hPa")),
        diagnostics=True,
    )
    assert res_pint.vmax._REGISTRY is ureg
    assert res_pint.pmin._REGISTRY is ureg
    assert np.isclose(res_pint.vmax.to("m / s").magnitude, res_si.vmax, rtol=1e-13)
    assert np.isclose(res_pint.pmin.to("Pa").magnitude, res_si.pmin, rtol=1e-13)
    assert res_pint.diagnostics is not None
    assert res_pint.diagnostics.cape_star._REGISTRY is ureg

    # Also check lift_parcel with Pint quantities
    cape_pint = lift_parcel(
        t_parcel=ureg.Quantity(fx.sst - 273.15, "degC"),
        r_parcel=ureg.Quantity(fx.r[0] * 1000.0, "g / kg"),
        p_parcel=ureg.Quantity(1000.0, "hPa"),
        p=ureg.Quantity(fx.p / 100.0, "hPa"),
        t=ureg.Quantity(fx.t - 273.15, "degC"),
        mixing_ratio=ureg.Quantity(fx.r * 1000.0, "g / kg"),
    )
    assert cape_pint.cape._REGISTRY is ureg
    assert cape_pint.cape.to("J / kg").magnitude > 0.0

    # Mixing Pint Quantities with a bare humidity array must raise TypeError
    with pytest.raises(TypeError, match="mixing_ratio"):
        potential_intensity(
            sst=ureg.Quantity(fx.sst, "K"),
            msl=ureg.Quantity(fx.msl, "Pa"),
            p=ureg.Quantity(fx.p, "Pa"),
            t=ureg.Quantity(fx.t, "K"),
            mixing_ratio=fx.r * 1000.0,
        )

    # Mixing different UnitRegistries must raise ValueError
    other_ureg = pint.UnitRegistry()
    with pytest.raises(ValueError, match="UnitRegistry"):
        potential_intensity(
            sst=other_ureg.Quantity(fx.sst, "K"),
            msl=ureg.Quantity(fx.msl, "Pa"),
            p=ureg.Quantity(fx.p, "Pa"),
            t=ureg.Quantity(fx.t, "K"),
            mixing_ratio=ureg.Quantity(fx.r, "kg / kg"),
        )


def test_xarray_era5_autodetect_ascending_p_and_strict_rejections():
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    fx = SOUNDING_FIXTURES["francine_issue77"]
    q_prof = fx.r / (1.0 + fx.r)

    # Construct an ERA5-like Dataset with ascending pressure_level (1 .. 1000 hPa)
    p_hpa_asc = (fx.p / 100.0)[::-1]
    t_asc = fx.t[::-1]
    q_asc = q_prof[::-1]

    ds_era5 = xr.Dataset(
        data_vars={
            "sst": (
                ("lat", "lon"),
                [[fx.sst, np.nan]],
                {"units": "K", "standard_name": "sea_surface_temperature"},
            ),
            "msl": (
                ("lat", "lon"),
                [[fx.msl, fx.msl]],
                {"units": "Pa", "standard_name": "air_pressure_at_mean_sea_level"},
            ),
            "t2m": (
                ("lat", "lon"),
                [[298.0, 295.0]],
                {"units": "K"},
            ),  # must NOT confuse 't' resolver!
            "r": (
                ("lat", "lon", "pressure_level"),
                np.full((1, 2, p_hpa_asc.size), 75.0),
                {"units": "%"},
            ),  # ERA5 RH!
            "t": (
                ("lat", "lon", "pressure_level"),
                np.broadcast_to(t_asc, (1, 2, p_hpa_asc.size)).copy(),
                {"units": "K", "standard_name": "air_temperature"},
            ),
            "q": (
                ("lat", "lon", "pressure_level"),
                np.broadcast_to(q_asc, (1, 2, p_hpa_asc.size)).copy(),
                {"units": "kg kg**-1", "standard_name": "specific_humidity"},
            ),
        },
        coords={
            "lat": [25.0],
            "lon": [-90.0, -95.0],
            "pressure_level": ("pressure_level", p_hpa_asc, {"units": "hPa"}),
        },
    )

    out = xr_pi.potential_intensity(ds_era5, diagnostics=True)
    ref = potential_intensity(
        sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, specific_humidity=q_prof, diagnostics=True
    )

    assert np.isclose(float(out["vmax"].isel(lat=0, lon=0)), ref.vmax, rtol=1e-14)
    assert np.isclose(float(out["pmin"].isel(lat=0, lon=0)), ref.pmin, rtol=1e-14)
    assert int(out["status"].isel(lat=0, lon=0)) == int(PotentialIntensityStatus.OK)
    assert int(out["status"].isel(lat=0, lon=1)) == int(PotentialIntensityStatus.MISSING_SST)
    assert "flag_values" in out["status"].attrs
    assert "flag_meanings" in out["status"].attrs
    assert "standard_name" not in out["vmax"].attrs
    assert "long_name" in out["vmax"].attrs

    # Must NEVER auto-guess surface pressure 'sp' when 'msl' is absent!
    ds_sp = ds_era5.rename({"msl": "sp"})
    ds_sp["sp"].attrs["standard_name"] = "surface_air_pressure"
    with pytest.raises(ValueError, match="surface pressure"):
        xr_pi.potential_intensity(ds_sp)

    # Must reject legacy 'q' with ambiguous non-CF metadata unless explicitly mapped
    ds_ambig_q = ds_era5.copy(deep=True)
    ds_ambig_q["q"].attrs = {"units": "g/kg", "standard_name": "Specific Humidity"}
    with pytest.raises(ValueError, match="specific_humidity='q' or mixing_ratio='q'"):
        xr_pi.potential_intensity(ds_ambig_q)

    # Must reject relative humidity '%' if passed explicitly
    with pytest.raises(ValueError, match="relative humidity"):
        xr_pi.potential_intensity(ds_era5, mixing_ratio="r")


def test_xarray_lazy_dask_multichunk_with_all_land_chunk():
    xr = pytest.importorskip("xarray")
    da = pytest.importorskip("dask.array")
    import tcpyPI.xarray as xr_pi

    fx = SOUNDING_FIXTURES["example"]
    nlat, nlon, nlev = 6, 8, fx.p.size
    sst_np = np.full((nlat, nlon), fx.sst - 273.15, dtype=np.float64)
    sst_np[:3, :] = np.nan  # First chunk (lat 0..2) is 100% land NaN!
    msl_np = np.full((nlat, nlon), fx.msl / 100.0, dtype=np.float64)
    t_np = np.broadcast_to(fx.t - 273.15, (nlat, nlon, nlev)).copy()
    r_np = np.broadcast_to(fx.r * 1000.0, (nlat, nlon, nlev)).copy()

    ds_eager = xr.Dataset(
        {
            "sst": (("lat", "lon"), sst_np, {"units": "degC"}),
            "msl": (("lat", "lon"), msl_np, {"units": "hPa"}),
            "t": (("lat", "lon", "p"), t_np, {"units": "degrees C"}),
            "mixing_ratio": (("lat", "lon", "p"), r_np, {"units": "g/kg"}),
        },
        coords={"p": ("p", fx.p / 100.0, {"units": "hPa"})},
    )
    ds_dask = ds_eager.chunk({"lat": 3, "lon": 4})

    out_lazy = xr_pi.potential_intensity(ds_dask, diagnostics=True)
    # Verify result is still a lazy Dask graph prior to .compute()
    assert isinstance(out_lazy["vmax"].variable._data, da.Array)

    out_computed = out_lazy.compute()
    out_eager = xr_pi.potential_intensity(ds_eager, diagnostics=True)
    xr.testing.assert_identical(out_computed, out_eager)

    # Chunking along vertical core dim must raise a clear ValueError
    ds_bad_vchunk = ds_eager.chunk({"p": 5})
    with pytest.raises(ValueError, match="Vertical dimension"):
        xr_pi.potential_intensity(ds_bad_vchunk)

    # CF-labeled Dask field with an unphysical cell (sst=0.0 K) and diagnostics=True must NOT
    # fail the Celsius heuristic on the single-cell chunk during .compute()!
    ds_2site = xr.Dataset(
        {
            "sst": (("site",), [fx.sst, 0.0], {"units": "K"}),
            "msl": (("site",), [fx.msl, fx.msl], {"units": "Pa"}),
            "t": (("site", "p"), np.stack([fx.t, fx.t], axis=0), {"units": "K"}),
            "mixing_ratio": (("site", "p"), np.stack([fx.r, fx.r], axis=0), {"units": "kg/kg"}),
        },
        coords={"p": ("p", fx.p, {"units": "Pa"})},
    )
    out_2site_eager = xr_pi.potential_intensity(ds_2site, diagnostics=True)
    out_2site_dask = xr_pi.potential_intensity(
        ds_2site.chunk({"site": 1}), diagnostics=True
    ).compute()
    assert list(out_2site_eager["status"].values) == [
        int(PotentialIntensityStatus.OK),
        int(PotentialIntensityStatus.UNPHYSICAL_INPUT),
    ]
    xr.testing.assert_identical(out_2site_dask, out_2site_eager)


def test_pint_xarray_quantified_round_trip():
    xr = pytest.importorskip("xarray")
    pint = pytest.importorskip("pint")
    pytest.importorskip("pint_xarray")

    ureg = pint.UnitRegistry(force_ndarray_like=True)
    fx = SOUNDING_FIXTURES["example"]

    ds = xr.Dataset(
        {
            "sst": (("x",), [fx.sst - 273.15], {"units": "degC"}),
            "msl": (("x",), [fx.msl / 100.0], {"units": "hPa"}),
            "t": (("x", "p"), (fx.t - 273.15)[None, :], {"units": "degC"}),
            "mixing_ratio": (("x", "p"), (fx.r * 1000.0)[None, :], {"units": "g / kg"}),
        },
        coords={"p": ("p", fx.p / 100.0, {"units": "hPa"})},
    )
    # 1. Standard `ds.pint.quantify()` leaves 1D index coord 'p' unquantified with attrs['units']
    ds_q = ds.pint.quantify(unit_registry=ureg)
    out_auto = tcpyPI.xarray.potential_intensity(ds_q, diagnostics=True)
    assert hasattr(out_auto["vmax"].variable._data, "_REGISTRY")
    assert out_auto["vmax"].variable._data._REGISTRY is ureg

    # 2. Explicit quantified DataArray for `p` also works identically
    p_q = xr.DataArray(
        ureg.Quantity(fx.p / 100.0, "hPa"),
        dims=("p",),
    )
    out_q = tcpyPI.xarray.potential_intensity(ds_q, p=p_q, diagnostics=True)
    assert out_q["vmax"].variable._data._REGISTRY is ureg
    assert np.isclose(
        out_q["vmax"].pint.to("m / s").pint.dequantify().values.item(),
        out_auto["vmax"].pint.to("m / s").pint.dequantify().values.item(),
        rtol=1e-14,
    )
    # Integer status and evaluations stay unquantified
    assert out_q["status"].dtype == np.uint8
    assert out_q["evaluations"].dtype == np.int32

    if importlib.util.find_spec("h5netcdf") is not None:
        deq = out_q.pint.dequantify()
        assert "units" in deq["vmax"].attrs


def test_dask_computes_quantified_results_and_plain_flags_together():
    xr = pytest.importorskip("xarray")
    pint = pytest.importorskip("pint")
    pytest.importorskip("pint_xarray")
    dask = pytest.importorskip("dask")
    from dask.callbacks import Callback

    ureg = pint.UnitRegistry(force_ndarray_like=True)
    ds = _hybrid_grid(xr).rename(q="mixing_ratio")
    expected = tcpyPI.xarray.potential_intensity(ds, diagnostics=True)
    quantified = ds.chunk({"site": 1}).pint.quantify(unit_registry=ureg)
    tasks = []
    with Callback(pretask=lambda key, *args: tasks.append(key)):
        lazy = tcpyPI.xarray.potential_intensity(quantified, diagnostics=True)
    assert not tasks
    (result,) = dask.compute(lazy)
    assert result.vmax.data._REGISTRY is ureg
    assert result.status.pint.units is None and result.status.dtype == np.uint8
    assert result.evaluations.pint.units is None and result.evaluations.dtype == np.int32
    xr.testing.assert_equal(result.pint.dequantify(), expected)


def test_batch_era5_pressure_stride_37_does_not_false_trigger_unit_guard():
    """512 x 37 reversed ERA5 profiles (100..100000 Pa) must not alias index 0 (100 Pa) as hPa."""
    fx = SOUNDING_FIXTURES["francine_issue77"]
    p_batch = np.tile(fx.p[::-1], (512, 1))
    t_batch = np.tile(fx.t[::-1], (512, 1))
    r_batch = np.tile(fx.r[::-1], (512, 1))

    res = potential_intensity(
        sst=np.full(512, fx.sst),
        msl=np.full(512, fx.msl),
        p=p_batch,
        t=t_batch,
        mixing_ratio=r_batch,
    )
    single = potential_intensity(sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r)
    assert np.all(res.status == int(single.status))
    np.testing.assert_allclose(res.vmax, single.vmax, rtol=0.0, atol=0.0)

    # Conversely, 512 copies of top-first profiles with g/kg humidity must still raise ValueError!
    with pytest.raises(ValueError, match="g/kg"):
        potential_intensity(
            sst=np.full(512, fx.sst),
            msl=np.full(512, fx.msl),
            p=p_batch,
            t=t_batch,
            mixing_ratio=r_batch * 1000.0,
        )


def test_public_namespace_has_no_module_function_shadowing():
    """Verify root tcpyPI is pure v2 without legacy clutter or module shadowing."""
    import types

    import tcpyPI.legacy as legacy_mod
    import tcpyPI.parcel as parcel_mod

    assert "pi" not in tcpyPI.__all__
    assert "cape" not in tcpyPI.__all__
    assert callable(tcpyPI.potential_intensity)
    assert not isinstance(tcpyPI.potential_intensity, types.ModuleType)
    assert isinstance(parcel_mod, types.ModuleType)
    assert isinstance(legacy_mod, types.ModuleType)
    assert parcel_mod.lift_parcel is tcpyPI.lift_parcel
    assert callable(legacy_mod.pi) and callable(legacy_mod.cape)


def test_xarray_multidataset_formats_stripped_metadata_and_arco_loader(monkeypatch, tmp_path):
    """Verify ERA5 (all 4 flavors), MERRA-2, CMIP6, GFS, WRF, stripped attrs, and open_arco_era5."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    fx = SOUNDING_FIXTURES["example"]
    q_prof = fx.r / (1.0 + fx.r)
    ref_mr = potential_intensity(sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r)
    ref_sh = potential_intensity(sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, specific_humidity=q_prof)

    # 1. Stripped metadata after xarray arithmetic: MUST reject by default (protecting dry g/kg
    #    data whose attrs were dropped by `ds * 1.0`), and succeed with explicit opt-in!
    ds_stripped = xr.Dataset(
        {
            "sst": (("y", "x"), [[fx.sst]]),
            "msl": (("y", "x"), [[fx.msl]]),
            "t": (("y", "x", "level"), fx.t[::-1][None, None, :]),
            "q": (("y", "x", "level"), q_prof[::-1][None, None, :]),
        },
        coords={"level": ("level", (fx.p / 100.0)[::-1])},  # 50..1000 hPa with NO units attr!
    )
    # Bare 'q' without attributes is never guessed as specific humidity
    with pytest.raises(ValueError, match="specific_humidity"):
        xr_pi.potential_intensity(ds_stripped, assume_si_units=True)
    # Missing units without assume_si_units=True raises ValueError independently of xarray's
    # arithmetic keep_attrs default (xarray <2026 drops attrs; xarray >=2026 keeps them).
    ds_dry_gkg = xr.Dataset(
        {
            "sst": ("x", [280.0], {"units": "K"}),
            "msl": ("x", [101_000.0], {"units": "Pa"}),
            "t": (("x", "level"), fx.t[None, :], {"units": "K"}),
            "q": (("x", "level"), np.minimum(fx.r * 1000.0, 0.85)[None, :], {"units": "g/kg"}),
        },
        coords={"level": ("level", fx.p / 100.0, {"units": "hPa"})},
    )
    ds_dry_gkg_no_units = ds_dry_gkg.copy(deep=True)
    ds_dry_gkg_no_units["q"].attrs.clear()
    with pytest.raises(ValueError, match="assume_si_units=True"):
        xr_pi.potential_intensity(ds_dry_gkg_no_units, mixing_ratio="q")
    with xr.set_options(keep_attrs=False):
        with pytest.raises(ValueError, match="assume_si_units=True"):
            xr_pi.potential_intensity(ds_dry_gkg * 1.0, mixing_ratio="q")

    # Unitless 1D horizontal MSL with assume_si_units=True must work for 1 site and N sites
    # without triggering 1D vertical-coordinate range inference!
    for n_sites in (1, 2):
        ds_unitless_msl = xr.Dataset(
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
        out_umsl = xr_pi.potential_intensity(ds_unitless_msl, assume_si_units=True)
        assert np.allclose(out_umsl["vmax"].values, ref_sh.vmax, rtol=1e-14)

    out_stripped = xr_pi.potential_intensity(
        ds_stripped, specific_humidity="q", assume_si_units=True
    )
    assert np.isclose(float(out_stripped["vmax"].values.item()), ref_sh.vmax, rtol=1e-14)

    # Un-attributed Celsius SST with assume_si_units=True must STILL fail plausibility guard!
    with pytest.raises(ValueError, match="Celsius"):
        xr_pi.potential_intensity(
            ds_stripped.assign(sst=ds_stripped["sst"] - 273.15),
            specific_humidity="q",
            assume_si_units=True,
        )

    # 2. 2024+ New CDS-Beta NetCDF (sst has standard_name='unknown', valid_time, pressure_level)
    ds_cds_beta = xr.Dataset(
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
    assert np.isclose(
        float(xr_pi.potential_intensity(ds_cds_beta)["vmax"].values.item()), ref_sh.vmax, rtol=1e-14
    )

    # 3. CDS cfgrib multi-Dataset sequence (conflicting scalar 'surface' / 'meanSea' coords)
    ds_grib_sfc = xr.Dataset(
        {
            "sst": (
                ("lat",),
                [fx.sst],
                {"units": "K", "standard_name": "unknown", "GRIB_shortName": "sst"},
            )
        },
        coords={"lat": [20.0], "surface": 0.0},
    )
    ds_grib_msl = xr.Dataset(
        {"msl": (("lat",), [fx.msl], {"units": "Pa", "GRIB_shortName": "msl"})},
        coords={"lat": [20.0], "meanSea": 0.0},
    )
    ds_grib_pl = xr.Dataset(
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
    out_grib = xr_pi.potential_intensity([ds_grib_sfc, ds_grib_msl, ds_grib_pl])
    assert np.isclose(float(out_grib["vmax"].values.item()), ref_sh.vmax, rtol=1e-14)

    # Conflicting timestamps or conflicting data variables in a sequence MUST raise MergeError!
    ds_sfc_sep10 = ds_grib_sfc.assign_coords(time=np.datetime64("2024-09-10"))
    ds_msl_sep10 = ds_grib_msl.assign_coords(time=np.datetime64("2024-09-10"))
    ds_pl_sep11 = ds_grib_pl.assign_coords(time=np.datetime64("2024-09-11"))
    with pytest.raises(xr.MergeError, match="time"):
        xr_pi.potential_intensity([ds_sfc_sep10, ds_msl_sep10, ds_pl_sep11])
    with pytest.raises(xr.MergeError, match="t"):
        xr_pi.potential_intensity(
            [ds_grib_sfc, ds_grib_msl, ds_grib_pl, ds_grib_pl.assign(t=ds_grib_pl["t"] + 2.0)]
        )
    # Explicit DataArray entry point (data=None) MUST also reject conflicting scalar timestamps!
    with pytest.raises(xr.MergeError, match="time"):
        xr_pi.potential_intensity(**_grib_dataarray_kwargs(ds_sfc_sep10, ds_msl_sep10, ds_pl_sep11))

    # Scalar timestamp vs 1D indexed time dimension MUST also raise MergeError across BOTH
    # Dataset sequences and explicit DataArray calls unless dropped explicitly!
    times_sep = np.array(["2024-09-10", "2024-09-11"], dtype="datetime64[D]")
    ds_sfc_2t = xr.Dataset(
        {
            "sst": (("time", "lat"), [[fx.sst], [fx.sst]], {"units": "K"}),
            "msl": (("time", "lat"), [[fx.msl], [fx.msl]], {"units": "Pa"}),
        },
        coords={"time": times_sep, "lat": [20.0]},
    )
    ds_pl_nov_scalar = ds_grib_pl.assign_coords(time=np.datetime64("2024-11-04"))
    for seq_order in ([ds_sfc_2t, ds_pl_nov_scalar], [ds_pl_nov_scalar, ds_sfc_2t]):
        with pytest.raises(xr.MergeError, match="time"):
            xr_pi.potential_intensity(seq_order)
    with pytest.raises(xr.MergeError, match="time"):
        xr_pi.potential_intensity(**_grib_dataarray_kwargs(ds_sfc_2t, ds_sfc_2t, ds_pl_nov_scalar))
    out_dropped_time = xr_pi.potential_intensity(
        sst=ds_sfc_2t["sst"],
        msl=ds_sfc_2t["msl"],
        p=ds_pl_nov_scalar.coords["isobaricInhPa"].drop_vars("time"),
        t=ds_pl_nov_scalar["t"].drop_vars("time"),
        specific_humidity=ds_pl_nov_scalar["q"].drop_vars("time"),
    )
    assert out_dropped_time["vmax"].shape == (2, 1)
    assert np.allclose(out_dropped_time["vmax"].values, ref_sh.vmax, rtol=1e-14)

    # Singleton indexed coordinate isel(time=[0]) + matching scalar coordinate isel(time=0)
    # represents the same date and MUST succeed, while mismatching dates raise!
    ds_sfc_1t = ds_sfc_2t.isel(time=[0])  # indexed time=['2024-09-10'] (size 1)
    ds_pl_sep10_scalar = ds_grib_pl.assign_coords(time=np.datetime64("2024-09-10"))
    for seq_1t in ([ds_sfc_1t, ds_pl_sep10_scalar], [ds_pl_sep10_scalar, ds_sfc_1t]):
        out_seq_1t = xr_pi.potential_intensity(seq_1t)
        assert out_seq_1t["vmax"].shape == (1, 1)
        assert np.isclose(float(out_seq_1t["vmax"].values.item()), ref_sh.vmax, rtol=1e-14)
    out_da_1t = xr_pi.potential_intensity(
        **_grib_dataarray_kwargs(ds_sfc_1t, ds_sfc_1t, ds_pl_sep10_scalar)
    )
    assert out_da_1t["vmax"].shape == (1, 1)
    assert np.isclose(float(out_da_1t["vmax"].values.item()), ref_sh.vmax, rtol=1e-14)
    with pytest.raises(xr.MergeError, match="time"):
        xr_pi.potential_intensity([ds_sfc_1t, ds_pl_nov_scalar])
    with pytest.raises(xr.MergeError, match="time"):
        xr_pi.potential_intensity(**_grib_dataarray_kwargs(ds_sfc_1t, ds_sfc_1t, ds_pl_nov_scalar))

    # 4. MERRA-2 (uppercase T, QV, SLP with CF alias 'air_pressure_at_sea_level', TSKINWTR, lev)
    ds_merra2 = xr.Dataset(
        {
            "TSKINWTR": (("lat",), [fx.sst], {"units": "K"}),
            "SLP": (
                ("lat",),
                [fx.msl],
                {"units": "Pa", "standard_name": "air_pressure_at_sea_level"},
            ),
            "T": (("lev", "lat"), fx.t[:, None], {"units": "K"}),
            "QV": (("lev", "lat"), q_prof[:, None], {"units": "kg kg-1"}),
        },
        coords={"lev": ("lev", fx.p / 100.0, {"units": "hPa"})},
    )
    assert np.isclose(
        float(xr_pi.potential_intensity(ds_merra2)["vmax"].values.item()), ref_sh.vmax, rtol=1e-14
    )

    # 5. CMIP6 (tos in degC, psl in Pa, ta in K, hus with units='1', plev in Pa)
    ds_cmip6 = xr.Dataset(
        {
            "tos": (("lat",), [fx.sst - 273.15], {"units": "degC"}),
            "psl": (("lat",), [fx.msl], {"units": "Pa"}),
            "ta": (("plev", "lat"), fx.t[:, None], {"units": "K"}),
            "hus": (("plev", "lat"), q_prof[:, None], {"units": "1"}),
        },
        coords={"plev": ("plev", fx.p, {"units": "Pa"})},
    )
    assert np.isclose(
        float(xr_pi.potential_intensity(ds_cmip6)["vmax"].values.item()), ref_sh.vmax, rtol=1e-14
    )

    # 6. GFS / NCEP (WTMP, PRMSL, TMP, SPFH, lv_ISBL0)
    ds_gfs = xr.Dataset(
        {
            "WTMP": (("lat",), [fx.sst], {"units": "K"}),
            "PRMSL": (("lat",), [fx.msl], {"units": "Pa"}),
            "TMP": (("lv_ISBL0", "lat"), fx.t[:, None], {"units": "K"}),
            "SPFH": (("lv_ISBL0", "lat"), q_prof[:, None], {"units": "kg/kg"}),
        },
        coords={"lv_ISBL0": ("lv_ISBL0", fx.p, {"units": "Pa"})},
    )
    assert np.isclose(
        float(xr_pi.potential_intensity(ds_gfs)["vmax"].values.item()), ref_sh.vmax, rtol=1e-14
    )

    # 7. WRF (SST, slp in hPa, tk in K, QVAPOR as mixing_ratio!, 3D pressure in hPa)
    ds_wrf = xr.Dataset(
        {
            "SST": (("south_north",), [fx.sst], {"units": "K"}),
            "slp": (("south_north",), [fx.msl / 100.0], {"units": "hPa"}),
            "tk": (("bottom_top", "south_north"), fx.t[:, None], {"units": "K"}),
            "QVAPOR": (("bottom_top", "south_north"), fx.r[:, None], {"units": "kg kg-1"}),
            "pressure": (("bottom_top", "south_north"), (fx.p / 100.0)[:, None], {"units": "hPa"}),
        }
    )
    assert np.isclose(
        float(xr_pi.potential_intensity(ds_wrf)["vmax"].values.item()), ref_mr.vmax, rtol=1e-14
    )

    # Raw wrfout perturbation T / P variables must NEVER be selected as air T or total pressure!
    ds_raw_wrf = xr.Dataset(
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
        xr_pi.potential_intensity(ds_raw_wrf)

    # CF standard_name='specific_humidity' must precede variable-name aliases ('mr', 'vap')
    # and honor exact CF specific_humidity on 'q' even when stored in 'g/kg'!
    for hum_name in ("mr", "vap", "q"):
        ds_cf_hum = xr.Dataset(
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
        out_cf_auto = xr_pi.potential_intensity(ds_cf_hum)
        out_cf_expl = xr_pi.potential_intensity(ds_cf_hum, specific_humidity=hum_name)
        assert np.isclose(float(out_cf_auto["vmax"].values.item()), ref_sh.vmax, rtol=1e-14)
        assert np.isclose(
            float(out_cf_auto["vmax"].values.item()),
            float(out_cf_expl["vmax"].values.item()),
            rtol=1e-15,
        )

    # A corrupt cell (q=1.01) in a CF-attributed Dataset must yield per-column UNPHYSICAL_INPUT,
    # NOT abort valid columns via the bare-array unit heuristic!
    q_2col = np.stack([q_prof, q_prof], axis=0)
    q_2col[1, 5] = 1.01
    ds_bad_cell = xr.Dataset(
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
    out_bad_cell = xr_pi.potential_intensity(ds_bad_cell)
    assert list(out_bad_cell["status"].values) == [
        int(PotentialIntensityStatus.OK),
        int(PotentialIntensityStatus.UNPHYSICAL_INPUT),
    ]
    assert np.isclose(float(out_bad_cell["vmax"].values[0]), ref_sh.vmax, rtol=1e-14)
    assert np.isnan(float(out_bad_cell["vmax"].values[1]))

    # 8. open_arco_era5: subsets 4 PI vars, flips lat slice on descending 90..-90 ERA5 grid,
    #    attaches units='hPa' to un-attributed 'level', and passes token='anon' for gs:// URLs!
    captured_kwargs: dict[str, object] = {}

    def _fake_open_zarr(store, **kwargs):
        captured_kwargs["store"] = store
        captured_kwargs.update(kwargs)
        lats = np.array([40.0, 30.0, 20.0, 10.0])  # descending ERA5 latitude!
        lons = np.array([260.0, 270.0])
        times = np.array(["2024-09-09", "2024-09-10"], dtype="datetime64[D]")
        n_t, n_l, n_y, n_x = 2, fx.p.size, 4, 2
        return xr.Dataset(
            {
                "sea_surface_temperature": (
                    ("time", "latitude", "longitude"),
                    np.full((n_t, n_y, n_x), fx.sst),
                    {"units": "K"},
                ),
                "mean_sea_level_pressure": (
                    ("time", "latitude", "longitude"),
                    np.full((n_t, n_y, n_x), fx.msl),
                    {"units": "Pa"},
                ),
                "temperature": (
                    ("time", "level", "latitude", "longitude"),
                    np.broadcast_to(fx.t[::-1][None, :, None, None], (n_t, n_l, n_y, n_x)).copy(),
                    {"units": "K"},
                ),
                "specific_humidity": (
                    ("time", "level", "latitude", "longitude"),
                    np.broadcast_to(q_prof[::-1][None, :, None, None], (n_t, n_l, n_y, n_x)).copy(),
                    {"units": "kg kg**-1"},
                ),
                "geopotential": (("time", "latitude", "longitude"), np.zeros((n_t, n_y, n_x))),
            },
            coords={
                "time": times,
                "level": (
                    "level",
                    (fx.p / 100.0)[::-1],
                    {"long_name": "pressure_level", "units": "Hectopascal(hPa)"},
                ),
                "latitude": lats,
                "longitude": lons,
            },
        )

    monkeypatch.setattr(xr, "open_zarr", _fake_open_zarr)
    arco_sub = xr_pi.open_arco_era5(
        time="2024-09-10", lat=slice(15.0, 35.0), lon=slice(255.0, 265.0)
    )
    assert captured_kwargs["storage_options"] == {"token": "anon"}
    assert "geopotential" not in arco_sub.data_vars
    assert list(arco_sub.coords["latitude"].values) == [30.0, 20.0]
    assert arco_sub.coords["level"].attrs["units"] == "hPa"
    arco_pi = xr_pi.potential_intensity(arco_sub)
    assert np.allclose(arco_pi["vmax"].values, ref_sh.vmax, rtol=1e-14)

    # Local store with level already in 'Pa' MUST preserve 'Pa' (not overwrite with 'hPa')!
    def _fake_open_zarr_pa(store, **kwargs):
        ds_z = _fake_open_zarr(store, **kwargs)
        return ds_z.assign_coords(
            level=("level", fx.p[::-1], {"long_name": "pressure_level", "units": "Pa"})
        )

    monkeypatch.setattr(xr, "open_zarr", _fake_open_zarr_pa)
    arco_pa = xr_pi.open_arco_era5(
        time="2024-09-10", lat=slice(15.0, 35.0), lon=slice(255.0, 265.0), store=tmp_path
    )
    assert arco_pa.coords["level"].attrs["units"] == "Pa"
    arco_pa_pi = xr_pi.potential_intensity(arco_pa)
    assert np.allclose(arco_pa_pi["vmax"].values, ref_sh.vmax, rtol=1e-14)

    # Custom store with upper-air levels 45000..5000 Pa (outside surface hPa/Pa inference bands):
    # explicit 'Pa' gives OK_TOP_TRUNCATED (~173.64 m/s), while missing 'units' stays missing
    # so potential_intensity raises ValueError instead of stamping 'hPa'!
    upper_mask = fx.p <= 45_000.0
    p_up = fx.p[upper_mask]
    t_up = fx.t[upper_mask]
    q_up = q_prof[upper_mask]

    def _make_upper_zarr(with_units: bool):
        def _opener(store, **kwargs):
            lvl_attrs = {"units": "Pa"} if with_units else {}
            return xr.Dataset(
                {
                    "sea_surface_temperature": (
                        ("latitude", "longitude"),
                        [[fx.sst]],
                        {"units": "K"},
                    ),
                    "mean_sea_level_pressure": (
                        ("latitude", "longitude"),
                        [[fx.msl]],
                        {"units": "Pa"},
                    ),
                    "temperature": (
                        ("level", "latitude", "longitude"),
                        t_up[:, None, None],
                        {"units": "K"},
                    ),
                    "specific_humidity": (
                        ("level", "latitude", "longitude"),
                        q_up[:, None, None],
                        {"units": "kg/kg"},
                    ),
                },
                coords={
                    "level": ("level", p_up, lvl_attrs),
                    "latitude": [20.0],
                    "longitude": [260.0],
                },
            )

        return _opener

    monkeypatch.setattr(xr, "open_zarr", _make_upper_zarr(with_units=True))
    ds_up_pa = xr_pi.open_arco_era5(store=tmp_path)
    out_up_pa = xr_pi.potential_intensity(ds_up_pa)
    assert int(out_up_pa["status"].values.item()) == int(PotentialIntensityStatus.OK_TOP_TRUNCATED)
    assert np.isclose(float(out_up_pa["vmax"].values.item()), 173.64, atol=0.05)

    monkeypatch.setattr(xr, "open_zarr", _make_upper_zarr(with_units=False))
    ds_up_unitless = xr_pi.open_arco_era5(store=tmp_path)
    assert "units" not in ds_up_unitless.coords["level"].attrs
    with pytest.raises(ValueError, match="units|Could not uniquely identify 'p'"):
        xr_pi.potential_intensity(ds_up_unitless)


def test_xarray_hybrid_level_coordinate_is_not_read_as_pressure():
    """A CF hybrid coordinate holds nominal levels: the per-column pressure field is used."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    fx = SOUNDING_FIXTURES["example"]
    ps = np.array([100_000.0, 90_000.0])
    b = fx.p / 100_000.0
    profile = ("site", "lev")
    ds = xr.Dataset(
        data_vars={
            "sst": ("site", [fx.sst, fx.sst], {"units": "K"}),
            "msl": ("site", [fx.msl, fx.msl], {"units": "Pa"}),
            "t": (profile, np.tile(fx.t, (2, 1)), {"units": "K"}),
            "q": (profile, np.tile(fx.r, (2, 1)), {"units": "kg/kg"}),
            "pressure": (
                profile,
                ps[:, None] * b[None, :],
                {"units": "Pa", "standard_name": "air_pressure"},
            ),
        },
        coords={
            "lev": (
                "lev",
                fx.p / 100.0,
                {
                    "units": "hPa",
                    "standard_name": "atmosphere_hybrid_sigma_pressure_coordinate",
                    "formula_terms": "a: hyam b: hybm p0: P0 ps: PS",
                },
            )
        },
    )
    names = {"sst": "sst", "msl": "msl", "t": "t", "mixing_ratio": "q"}
    detected = xr_pi.identify_dataset_variables(ds, **names)
    assert detected["p"].name == "pressure"
    auto = xr_pi.potential_intensity(ds, **names)
    explicit = xr_pi.potential_intensity(ds, p="pressure", **names)
    np.testing.assert_array_equal(auto["vmax"].values, explicit["vmax"].values)
    assert auto["vmax"].values[0] != auto["vmax"].values[1]

    # The per-column pressure is also found by its standard name (CAM "PMID", CMIP6 "pfull"),
    # and a pressure axis that is not the vertical dimension of t is passed over.
    for p_name in ("PMID", "pfull"):
        renamed = ds.rename({"pressure": p_name}).assign_coords(
            plev=("plev", [100_000.0, 85_000.0], {"units": "Pa"})
        )
        assert xr_pi.identify_dataset_variables(renamed, **names)["p"].name == p_name
    # Two air-pressure fields on the vertical dimension are ambiguous.
    twice = ds.rename({"pressure": "pa_mid"}).assign(pa_alt=lambda d: d["pa_mid"] * 1.0)
    twice["pa_alt"].attrs = dict(ds["pressure"].attrs)
    for alias in ("pa_alt", "P", "pressure"):
        named = twice if alias == "pa_alt" else twice.rename(pa_alt=alias)
        with pytest.raises(ValueError, match="Ambiguous 'p'"):
            xr_pi.identify_dataset_variables(named, **names)
        other = 1.03 * named["pa_mid"]
        other.attrs = {"units": "Pa", "long_name": "pressure at lower layer interface"}
        named = named.assign({alias: other})
        assert xr_pi.identify_dataset_variables(named, **names)["p"].name == "pa_mid"
        xr.testing.assert_identical(
            xr_pi.potential_intensity(named, **names),
            xr_pi.potential_intensity(named, p="pa_mid", **names),
        )

    # Without a pressure field the nominal levels are refused, not used.
    with pytest.raises(ValueError, match="holds nominal levels"):
        xr_pi.identify_dataset_variables(ds.drop_vars("pressure"), **names)
    # An explicit choice is respected.
    assert xr_pi.identify_dataset_variables(ds, p="lev", **names)["p"].name == "lev"


@pytest.mark.parametrize(
    "long_name",
    ["ref full pressure level", "approx full pressure level", "Nominal pressure", "sigma level"],
)
def test_xarray_reference_pressure_axis_is_not_read_as_pressure(long_name):
    """A 1-D axis labelled as reference levels (FV3 / GFDL ``pfull``) is not the pressure."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    fx = SOUNDING_FIXTURES["example"]
    ps = np.array([100_000.0, 90_000.0])
    profile = ("site", "pfull")
    axis = {"units": "hPa", "long_name": long_name}
    ds = xr.Dataset(
        data_vars={
            "sst": ("site", [fx.sst, fx.sst], {"units": "K"}),
            "msl": ("site", [fx.msl, fx.msl], {"units": "Pa"}),
            "t": (profile, np.tile(fx.t, (2, 1)), {"units": "K"}),
            "q": (profile, np.tile(fx.r, (2, 1)), {"units": "kg/kg"}),
            "pres_full": (profile, ps[:, None] * (fx.p / 100_000.0)[None, :], {"units": "Pa"}),
        },
        coords={"pfull": ("pfull", fx.p / 100.0, axis)},
    )
    names = {"sst": "sst", "msl": "msl", "t": "t", "mixing_ratio": "q"}
    # The file names its pressure field in no way this adapter knows: ask, do not guess.
    with pytest.raises(ValueError, match="holds nominal levels"):
        xr_pi.identify_dataset_variables(ds, **names)
    assert xr_pi.identify_dataset_variables(ds, p="pfull", **names)["p"].name == "pfull"
    # With its standard name the field is found.
    ds["pres_full"].attrs["standard_name"] = "air_pressure"
    assert xr_pi.identify_dataset_variables(ds, **names)["p"].name == "pres_full"
    # The same axis under a name on the pressure list is refused as well.
    by_name = ds.drop_vars("pres_full").rename({"pfull": "lev"})
    with pytest.raises(ValueError, match="holds nominal levels"):
        xr_pi.identify_dataset_variables(by_name, **names)
    # An axis that says it is the air pressure is believed, whatever its long name.
    ds["pfull"].attrs["standard_name"] = "air_pressure"
    assert xr_pi.identify_dataset_variables(ds.drop_vars("pres_full"), **names)["p"].name == "pfull"


@pytest.mark.parametrize(
    "long_name",
    ["pressure", "pressure_level", "vertical level", "Level", "Isobaric surface", "air_pressure"],
)
def test_xarray_isobaric_axis_long_names_are_read_as_pressure(long_name):
    """The axis labels of the common reanalyses and of CMIP6 are not taken for nominal levels."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    fx = SOUNDING_FIXTURES["example"]
    ds = xr.Dataset(
        data_vars={
            "sst": ((), fx.sst, {"units": "K"}),
            "msl": ((), fx.msl, {"units": "Pa"}),
            "t": ("lev", fx.t, {"units": "K"}),
            "q": ("lev", fx.r, {"units": "kg/kg"}),
        },
        coords={"lev": ("lev", fx.p / 100.0, {"units": "hPa", "long_name": long_name})},
    )
    names = {"sst": "sst", "msl": "msl", "t": "t", "mixing_ratio": "q"}
    assert xr_pi.identify_dataset_variables(ds, **names)["p"].name == "lev"


def test_xarray_pressure_field_is_preferred_to_an_unmarked_axis():
    """An axis in pressure units yields to an air-pressure field on the dimensions of t."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    fx = SOUNDING_FIXTURES["example"]
    ps = np.array([100_000.0, 90_000.0])
    field = ps[:, None] * (fx.p / 100_000.0)[None, :]
    profile = ("site", "lev")
    air_pressure = {"units": "Pa", "standard_name": "air_pressure"}
    ds = xr.Dataset(
        data_vars={
            "sst": ("site", [fx.sst, fx.sst], {"units": "K"}),
            "msl": ("site", [fx.msl, fx.msl], {"units": "Pa"}),
            "t": (profile, np.tile(fx.t, (2, 1)), {"units": "K"}),
            "q": (profile, np.tile(fx.r, (2, 1)), {"units": "kg/kg"}),
            "pmid_field": (profile, field, air_pressure),
        },
        coords={"lev": ("lev", fx.p / 100.0, {"units": "hPa"})},
    )
    names = {"sst": "sst", "msl": "msl", "t": "t", "mixing_ratio": "q"}
    assert xr_pi.identify_dataset_variables(ds, **names)["p"].name == "pmid_field"
    # Without the field, and when the axis itself is the air pressure, the axis is used.
    assert xr_pi.identify_dataset_variables(ds.drop_vars("pmid_field"), **names)["p"].name == "lev"
    ds["lev"].attrs["standard_name"] = "air_pressure"
    assert xr_pi.identify_dataset_variables(ds, **names)["p"].name == "lev"

    # A pressure on the layer interfaces is not the pressure of t.
    edges = np.concatenate([field, field[:, -1:] * 0.5], axis=1)
    staggered = ds.drop_vars("pmid_field").assign(pressure=(("site", "ilev"), edges, air_pressure))
    assert xr_pi.identify_dataset_variables(staggered, **names)["p"].name == "lev"
    staggered["lev"].attrs = {"units": "hPa", "long_name": "ref full pressure level"}
    with pytest.raises(ValueError, match="holds nominal levels"):
        xr_pi.identify_dataset_variables(staggered, **names)


def _hybrid_grid(xr, *, p_name="PMID", p_attrs=None, lev_attrs=None, time=False):
    """Two sites on hybrid levels whose pressures differ, with a nominal ``lev`` axis in hPa."""
    fx = SOUNDING_FIXTURES["example"]
    ps = np.array([100_000.0, 90_000.0])
    field = ps[:, None] * (fx.p / 100_000.0)[None, :]
    lead = ("time",) if time else ()
    grow = (lambda a: np.broadcast_to(a, (3, *a.shape)).copy()) if time else (lambda a: a)
    if p_attrs is None:
        p_attrs = {"units": "Pa", "standard_name": "air_pressure"}
    if lev_attrs is None:
        lev_attrs = {"units": "hPa", "formula_terms": "a: hyam b: hybm p0: P0 ps: PS"}
    coords = {"lev": ("lev", fx.p / 100.0, lev_attrs)}
    if time:
        coords["time"] = ("time", np.array(["2020-01-01", "2020-01-02", "2020-01-03"], "M8[ns]"))
    return xr.Dataset(
        data_vars={
            "sst": ("site", [fx.sst, fx.sst], {"units": "K"}),
            "msl": ("site", [fx.msl, fx.msl], {"units": "Pa"}),
            "t": ((*lead, "site", "lev"), grow(np.tile(fx.t, (2, 1))), {"units": "K"}),
            "q": ((*lead, "site", "lev"), grow(np.tile(fx.r, (2, 1))), {"units": "kg/kg"}),
            p_name: (("site", "lev"), field, p_attrs),
        },
        coords=coords,
    )


_HYBRID_NAMES = {"sst": "sst", "msl": "msl", "t": "t", "mixing_ratio": "q"}


@pytest.mark.parametrize("quantified", [False, True])
def test_xarray_converts_low_precision_inputs_before_applying_sst_cutoff(quantified):
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    warm = np.nextafter(np.float32(30), np.float32(31))
    ds = (
        _hybrid_grid(xr)
        .rename(q="mixing_ratio")
        .assign(
            sst=("site", np.array([30, warm], dtype="f4"), {"units": "degC"}),
            msl=("site", np.full(2, 1010, dtype="f2"), {"units": "hPa"}),
        )
    )
    options = PotentialIntensityOptions(sst_min=303.15)
    control = xr_pi.potential_intensity(ds.astype("float64"), options=options)
    if quantified:
        pint = pytest.importorskip("pint")
        pytest.importorskip("pint_xarray")
        ds = ds.pint.quantify(unit_registry=pint.UnitRegistry(force_ndarray_like=True))
    out = xr_pi.potential_intensity(ds, options=options)
    assert list(out.status.values) == [
        PotentialIntensityStatus.COLD_SST,
        PotentialIntensityStatus.OK,
    ]
    wind = out.vmax.pint.dequantify() if quantified else out.vmax
    np.testing.assert_array_equal(wind.values, control.vmax.values)


def test_cf_pressure_does_not_disappear_when_its_units_need_conversion():
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    ds = _hybrid_grid(xr, p_name="p_air", lev_attrs={"units": "hPa"}).rename(q="mixing_ratio")
    expected = xr_pi.potential_intensity(ds, p="p_air")
    assert expected.vmax[0] != expected.vmax[1]
    for units, scale in (("bar", 1e-5), ("atm", 1 / 101325), ("dyn cm-2", 10), ("kg m-1 s-2", 1)):
        field = ds.p_air * scale
        field.attrs = {"standard_name": "air_pressure", "units": units}
        other = ds.assign(p_air=field)
        assert xr_pi.identify_dataset_variables(other)["p"].name == "p_air"
        if importlib.util.find_spec("pint") is None:
            with pytest.raises(ValueError, match="install 'pint'"):
                xr_pi.potential_intensity(other)
        else:
            xr.testing.assert_allclose(xr_pi.potential_intensity(other), expected)

    ds.p_air.attrs["units"] = "meters"
    with pytest.raises(ValueError, match="meters"):
        xr_pi.potential_intensity(ds)


def test_xarray_pressure_candidates_lie_on_the_grid_of_t():
    """Cell bounds and pressures on another grid are not the pressure of the sounding."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    fx = SOUNDING_FIXTURES["example"]
    edges = np.stack([fx.p * 1.01, fx.p * 0.99], axis=1) / 100.0
    air_pressure = {"units": "hPa", "standard_name": "air_pressure"}
    ds = xr.Dataset(
        data_vars={
            "sst": ("site", [fx.sst, fx.sst], {"units": "K"}),
            "msl": ("site", [fx.msl, fx.msl], {"units": "Pa"}),
            "t": (("site", "lev"), np.tile(fx.t, (2, 1)), {"units": "K"}),
            "q": (("site", "lev"), np.tile(fx.r, (2, 1)), {"units": "kg/kg"}),
            "lev_bounds": (("lev", "bnds"), edges, air_pressure),
        },
        coords={"lev": ("lev", fx.p / 100.0, {"units": "hPa", "axis": "Z"})},
    )
    for holder in ("attrs", "encoding"):  # the two places xarray keeps the CF attribute
        marked = ds.copy()
        getattr(marked["lev"], holder)["bounds"] = "lev_bounds"
        assert xr_pi.identify_dataset_variables(marked, **_HYBRID_NAMES)["p"].name == "lev"
        out = xr_pi.potential_intensity(marked, **_HYBRID_NAMES)
        assert out["vmax"].dims == ("site",)
    # Unmarked bounds still have a dimension that t lacks.
    assert xr_pi.identify_dataset_variables(ds, **_HYBRID_NAMES)["p"].name == "lev"

    # An air pressure of other columns does not lend its dimension to the result.
    other = ds.drop_vars("lev_bounds").assign(
        air_pressure=(("station", "lev"), np.tile(fx.p, (3, 1)), {**air_pressure, "units": "Pa"})
    )
    assert xr_pi.identify_dataset_variables(other, **_HYBRID_NAMES)["p"].name == "lev"
    assert xr_pi.potential_intensity(other, **_HYBRID_NAMES)["vmax"].dims == ("site",)


def test_xarray_time_is_not_the_vertical_dimension():
    """With surface fields that have no time, the soundings still run along the levels."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    ds = _hybrid_grid(xr, p_name="P_AIR", time=True)
    explicit = xr_pi.potential_intensity(ds, p="P_AIR", **_HYBRID_NAMES)
    assert set(explicit["vmax"].dims) == {"site", "time"}
    # A surface pressure called "P" is not the pressure of the levels ...
    surface = {"units": "Pa", "standard_name": "surface_air_pressure"}
    with_surface = ds.assign(P=(("site", "time"), np.full((2, 3), 100_000.0), surface))
    assert xr_pi.identify_dataset_variables(with_surface, **_HYBRID_NAMES)["p"].name == "P_AIR"
    auto = xr_pi.potential_intensity(with_surface, **_HYBRID_NAMES)
    assert set(auto["vmax"].dims) == {"site", "time"}
    np.testing.assert_array_equal(
        auto["vmax"].transpose("site", "time").values,
        explicit["vmax"].transpose("site", "time").values,
    )
    # ... also when it is the only variable under a listed name and has levels to offer.
    alone = with_surface.drop_vars("P_AIR")
    with pytest.raises(ValueError, match="holds nominal levels"):
        xr_pi.identify_dataset_variables(alone, **_HYBRID_NAMES)

    # A time-varying surface humidity or temperature is not a profile either.
    cf = ds.rename({"t": "ta", "q": "hus"})
    cf["ta"].attrs["standard_name"] = "air_temperature"
    cf["hus"].attrs.update(units="1", standard_name="specific_humidity")
    near = (("time", "site"), np.full((3, 2), 0.015))
    cf = cf.assign(
        huss=(*near, {"units": "1", "standard_name": "specific_humidity"}),
        tas=(near[0], np.full((3, 2), 299.0), {"units": "K", "standard_name": "air_temperature"}),
    )
    found = xr_pi.identify_dataset_variables(cf, sst="sst", msl="msl")
    assert (found["t"].name, found["humidity"].name, found["p"].name) == ("ta", "hus", "P_AIR")


def test_xarray_two_metre_fields_with_a_height_of_length_one_are_not_profiles():
    """CMIP6 ``huss`` and ``tas`` keep a ``height`` dimension of length one."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    ds = _hybrid_grid(xr).rename({"t": "ta", "q": "hus"})
    ds["ta"].attrs["standard_name"] = "air_temperature"
    ds["hus"].attrs.update(units="1", standard_name="specific_humidity")
    near = (("site", "height"), np.full((2, 1), 0.015))
    ds = ds.assign(
        huss=(*near, {"units": "1", "standard_name": "specific_humidity"}),
        ta_2m=(near[0], np.full((2, 1), 299.0), {"units": "K", "standard_name": "air_temperature"}),
    ).assign_coords(height=("height", [2.0], {"units": "m", "standard_name": "height"}))
    found = xr_pi.identify_dataset_variables(ds, sst="sst", msl="msl")
    assert (found["t"].name, found["humidity"].name) == ("ta", "hus")


@pytest.mark.parametrize("decode_coords", [True, "all"])
def test_xarray_hybrid_file_reads_the_same_under_both_coordinate_decodings(tmp_path, decode_coords):
    """``decode_coords="all"`` moves ``formula_terms`` to the encoding of the coordinate."""
    xr = pytest.importorskip("xarray")
    pytest.importorskip("h5netcdf")
    import tcpyPI.xarray as xr_pi

    path = tmp_path / "hybrid.nc"
    attrs = {"units": "Pa", "long_name": "Air pressure on hybrid levels"}
    grid = _hybrid_grid(xr, p_attrs=attrs)
    n_lev = grid.sizes["lev"]
    grid.assign(  # xarray drops a formula whose terms are not all in the file
        hyam=("lev", np.zeros(n_lev)),
        hybm=("lev", np.linspace(1.0, 0.1, n_lev)),
        P0=((), 100_000.0),
        PS=("site", [100_000.0, 90_000.0]),
    ).to_netcdf(path, engine="h5netcdf")
    with xr.open_dataset(path, engine="h5netcdf", decode_coords=decode_coords) as ds:
        assert xr_pi.identify_dataset_variables(ds, **_HYBRID_NAMES)["p"].name == "PMID"
        vmax = xr_pi.potential_intensity(ds, **_HYBRID_NAMES)["vmax"].values
    assert vmax[0] != vmax[1]


def test_xarray_air_pressure_is_found_as_an_auxiliary_coordinate_and_in_one_column():
    """Storing the pressures as a coordinate, or selecting a column, keeps them discoverable."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    ds = _hybrid_grid(xr, p_name="P_AIR")
    grid = xr_pi.potential_intensity(ds, **_HYBRID_NAMES)["vmax"].values
    as_coord = ds.set_coords("P_AIR")
    assert xr_pi.identify_dataset_variables(as_coord, **_HYBRID_NAMES)["p"].name == "P_AIR"
    np.testing.assert_array_equal(
        xr_pi.potential_intensity(as_coord, **_HYBRID_NAMES)["vmax"].values, grid
    )

    # One column: the pressures are 1-D now, and they are still not the nominal axis.
    for lev_attrs in (None, {"units": "hPa"}):  # hybrid axis, and an axis with no marker
        for p_attrs in (
            {"units": "Pa", "standard_name": "air_pressure"},
            {"units": "Pa", "long_name": "Air pressure on hybrid levels"},
        ):
            if lev_attrs is not None and "standard_name" not in p_attrs:
                continue  # nothing tells such an axis from an isobaric one
            column = _hybrid_grid(xr, p_attrs=p_attrs, lev_attrs=lev_attrs).isel(site=1)
            assert xr_pi.identify_dataset_variables(column, **_HYBRID_NAMES)["p"].name == "PMID"
            one = xr_pi.potential_intensity(column, **_HYBRID_NAMES)["vmax"].values
            assert float(one) == grid[1]


def test_xarray_explicit_names_resolve_the_levels_when_surface_fields_have_no_time():
    """Naming every variable works with static ``sst`` and ``msl`` and time on the profiles."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    ds = _hybrid_grid(xr, time=True)
    full = (
        ("time", "site", "lev"),
        np.broadcast_to(ds["PMID"].values, (3, 2, ds.sizes["lev"])).copy(),
    )
    ds = ds.assign(PMID=(*full, {"units": "Pa"}))
    out = xr_pi.potential_intensity(ds, p="PMID", **_HYBRID_NAMES)
    assert set(out["vmax"].dims) == {"site", "time"}
    assert np.all(np.isfinite(out["vmax"].values))


def test_xarray_assume_si_units_corners():
    """Pressures without units: by standard name, as a Dask array, and above the hPa range."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    names = {**_HYBRID_NAMES, "assume_si_units": True}
    ds = _hybrid_grid(xr, p_name="P_AIR", p_attrs={"standard_name": "air_pressure"})
    assert xr_pi.identify_dataset_variables(ds, **names)["p"].name == "P_AIR"

    # A 1-D pressure in Pa that starts above the surface range is taken as Pa, as N-D ones are.
    fx = SOUNDING_FIXTURES["example"]
    keep = fx.p <= 45_000.0
    column = xr.Dataset(
        data_vars={
            "sst": ((), fx.sst),
            "msl": ((), fx.msl),
            "t": ("lev", fx.t[keep]),
            "q": ("lev", fx.r[keep]),
            "pres": ("lev", fx.p[keep]),
        }
    )
    col_names = {**names, "p": "pres"}
    assert np.isfinite(float(xr_pi.potential_intensity(column, **col_names)["vmax"]))
    with pytest.raises(ValueError, match="no 'units' attribute"):  # 450 could be hPa or Pa
        xr_pi.potential_intensity(column.assign(pres=column["pres"] / 100.0), **col_names)

    # A Dask-backed 1-D pressure is not computed while the graph is built.
    dask = pytest.importorskip("dask")
    dask_array = pytest.importorskip("dask.array")
    computed = []
    values = column["pres"].values
    load = dask.delayed(lambda: (computed.append(1), values)[1])()
    lazy = column.chunk({"lev": -1})
    lazy["pres"] = ("lev", dask_array.from_delayed(load, values.shape, values.dtype))
    out = xr_pi.potential_intensity(lazy, **col_names)
    assert not computed
    assert np.isfinite(float(out["vmax"].compute()))


_ON_HYBRID_LEVELS = {"units": "Pa", "long_name": "Air pressure on hybrid levels"}


@pytest.mark.parametrize(
    "long_name",
    [
        "ref full pressure level",
        "atmosphere hybrid sigma pressure coordinate",
        "hybrid pressure level",
        "hybrid pressure levels at layer midpoints",
        "hybrid level at midpoints",
    ],
)
def test_xarray_reference_pressures_stay_refused_when_the_axis_is_demoted(tmp_path, long_name):
    """``swap_dims`` and ``reset_coords`` change no value, so they change no wind."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    lev_attrs = {"units": "hPa", "long_name": long_name}
    ds = _hybrid_grid(xr, p_attrs=_ON_HYBRID_LEVELS, lev_attrs=lev_attrs)
    expected = xr_pi.potential_intensity(ds, p="PMID", **_HYBRID_NAMES)["vmax"].values
    assert expected[0] != expected[1]
    index = ("lev", np.arange(ds.sizes["lev"]))
    swapped = ds.assign_coords(model_level_number=index).swap_dims({"lev": "model_level_number"})
    variants = {"axis": ds, "auxiliary": swapped, "data variable": swapped.reset_coords("lev")}
    if importlib.util.find_spec("h5netcdf") is not None:
        swapped.to_netcdf(tmp_path / "swapped.nc", engine="h5netcdf")
        variants["reopened"] = xr.open_dataset(tmp_path / "swapped.nc", engine="h5netcdf").load()
    for label, variant in variants.items():
        assert xr_pi.identify_dataset_variables(variant, **_HYBRID_NAMES)["p"].name == "PMID", label
        out = xr_pi.potential_intensity(variant, **_HYBRID_NAMES)
        np.testing.assert_array_equal(out["vmax"].values, expected, err_msg=label)

    # A level system named without "pressure" marks a demoted axis too, and with no other
    # pressure the reference values are refused instead of read ...
    labelled = swapped.drop_vars("PMID")
    labelled["lev"].attrs = {"units": "hPa", "long_name": "hybrid level at midpoints"}
    for variant in (labelled, labelled.reset_coords("lev")):
        with pytest.raises(ValueError, match="Could not uniquely identify 'p'"):
            xr_pi.identify_dataset_variables(variant, **_HYBRID_NAMES)
    # ... while the pressure of one column on hybrid levels is a pressure.
    column = ds.isel(site=0).drop_vars("lev")
    assert xr_pi.identify_dataset_variables(column, **_HYBRID_NAMES)["p"].name == "PMID"
    assert np.isclose(
        float(xr_pi.potential_intensity(column, **_HYBRID_NAMES)["vmax"]), expected[0]
    )


def _scalar_surface_grid(xr, dims, coords=None, p_attrs=None):
    """Scalar SST / MSL over profiles whose two columns have different pressures."""
    fx = SOUNDING_FIXTURES["example"]
    field = np.array([100_000.0, 90_000.0])[:, None] * (fx.p / 100_000.0)[None, :]
    shape = (*(2,) * (len(dims) - 1), fx.p.size)
    grow = lambda a: np.broadcast_to(a, shape).copy()  # noqa: E731
    p_attrs = p_attrs or _ON_HYBRID_LEVELS
    return xr.Dataset(
        data_vars={
            "sst": ((), fx.sst, {"units": "K"}),
            "msl": ((), fx.msl, {"units": "Pa"}),
            "t": (dims, grow(fx.t), {"units": "K"}),
            "q": (dims, grow(fx.r), {"units": "kg/kg"}),
            "PMID": (dims, grow(field), p_attrs),
        },
        coords=coords or {},
    )


def test_xarray_latitude_declared_by_its_units_is_not_the_vertical():
    """Scalar surface fields leave ``lat`` beside ``lev``; its units say which it is."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    fx = SOUNDING_FIXTURES["example"]
    hybrid = {"units": "hPa", "axis": "Z", "formula_terms": "a: hyam b: hybm p0: P0 ps: PS"}
    expected = None
    for lat_attrs in ({"units": "degrees_north", "axis": "Y"}, {"units": "degrees_north"}):
        coords = {"lat": ("lat", [10.0, 12.0], lat_attrs), "lev": ("lev", fx.p / 100.0, hybrid)}
        ds = _scalar_surface_grid(xr, ("lat", "lev"), coords)
        explicit = xr_pi.potential_intensity(ds, p="PMID", **_HYBRID_NAMES)
        assert explicit["vmax"].dims == ("lat",)
        expected = explicit["vmax"].values if expected is None else expected
        np.testing.assert_array_equal(explicit["vmax"].values, expected)
        # A surface pressure along latitude is not the pressure of the levels.
        surface = {"units": "Pa", "long_name": "surface pressure"}
        with_surface = ds.assign(P=("lat", [100_000.0, 90_000.0], surface))
        assert xr_pi.identify_dataset_variables(with_surface, **_HYBRID_NAMES)["p"].name == "PMID"
        auto = xr_pi.potential_intensity(with_surface, **_HYBRID_NAMES)
        np.testing.assert_array_equal(auto["vmax"].values, expected)
    assert expected[0] != expected[1]


@pytest.mark.parametrize(
    "dims",
    [("y", "x", "lev"), ("south_north", "west_east", "bottom_top"), ("a", "b", "lev")],
)
def test_xarray_scalar_surface_fields_over_gridded_profiles(dims):
    """Horizontal names and a named level settle the vertical without coordinates."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    air_pressure = {"units": "Pa", "standard_name": "air_pressure"}
    ds = _scalar_surface_grid(xr, dims, p_attrs=air_pressure)
    for names in ({"p": "PMID", **_HYBRID_NAMES}, _HYBRID_NAMES):
        out = xr_pi.potential_intensity(ds, **names)
        assert out["vmax"].dims == dims[:2]
        assert np.all(np.isfinite(out["vmax"].values))
    # Nothing tells three unnamed, unmarked dimensions apart.
    unnamed = ds.rename(dict(zip(dims, ("a", "b", "c"), strict=True)))
    with pytest.raises(ValueError, match="Could not uniquely determine vertical dimension"):
        xr_pi.potential_intensity(unnamed, p="PMID", **_HYBRID_NAMES)


def test_xarray_named_profiles_keep_their_only_shared_dimension():
    """The screens of the variable search do not veto the axis of variables that were named."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    ds = _hybrid_grid(xr, p_name="P_AIR")
    expected = xr_pi.potential_intensity(ds, p="P_AIR", **_HYBRID_NAMES)["vmax"].values
    labels = [f"L{i:03d}" for i in range(ds.sizes["lev"])]
    labelled = ds.assign_coords(lev=("lev", labels, {"axis": "Z"}))
    for names in ({"p": "P_AIR", **_HYBRID_NAMES}, _HYBRID_NAMES):
        out = xr_pi.potential_intensity(labelled, **names)
        np.testing.assert_array_equal(out["vmax"].values, expected)
    # Without the CF axis the labels are still accepted for named variables.
    bare = ds.assign_coords(lev=("lev", labels))
    out = xr_pi.potential_intensity(bare, p="P_AIR", **_HYBRID_NAMES)
    np.testing.assert_array_equal(out["vmax"].values, expected)

    # One level is not a sounding: the kernel says so for each site.
    out = xr_pi.potential_intensity(ds.isel(lev=[0]), p="P_AIR", **_HYBRID_NAMES)
    assert out["vmax"].dims == ("site",) and np.all(np.isnan(out["vmax"].values))
    unphysical = int(tcpyPI.PotentialIntensityStatus.UNPHYSICAL_INPUT)
    assert out["status"].values.tolist() == [unphysical, unphysical]


def test_xarray_unitless_air_pressure_axis_under_assume_si_units():
    """``standard_name="air_pressure"`` identifies a unitless axis whose values look like Pa."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    fx = SOUNDING_FIXTURES["example"]
    marks = {"axis": "Z", "standard_name": "air_pressure"}
    ds = xr.Dataset(
        data_vars={"sst": ((), fx.sst), "msl": ((), fx.msl), "t": ("z", fx.t), "q": ("z", fx.r)},
        coords={"z": ("z", fx.p, marks)},
    )
    explicit = xr_pi.potential_intensity(ds, p="z", assume_si_units=True, **_HYBRID_NAMES)
    auto = xr_pi.potential_intensity(ds, assume_si_units=True, **_HYBRID_NAMES)
    assert float(auto["vmax"]) == float(explicit["vmax"]) > 0.0
    in_hpa = ds.assign_coords(z=("z", fx.p / 100.0, marks))
    assert float(
        xr_pi.potential_intensity(in_hpa, assume_si_units=True, **_HYBRID_NAMES)["vmax"]
    ) == (pytest.approx(float(explicit["vmax"]), rel=1e-12))
    # Values that look like neither Pa nor hPa are still refused, as are missing units.
    implausible = ds.assign_coords(z=("z", fx.p / 1.0e4, marks))
    for names in (_HYBRID_NAMES, {"p": "z", **_HYBRID_NAMES}):
        with pytest.raises(ValueError, match="no 'units' attribute"):
            xr_pi.potential_intensity(implausible, assume_si_units=True, **names)
    with pytest.raises(ValueError):
        xr_pi.potential_intensity(ds, **_HYBRID_NAMES)

    # A profile that starts aloft is discovered as it is read when named: as Pa.
    keep = fx.p <= 45_000.0
    aloft = ds.isel(z=keep)
    explicit = xr_pi.potential_intensity(aloft, p="z", assume_si_units=True, **_HYBRID_NAMES)
    auto = xr_pi.potential_intensity(aloft, assume_si_units=True, **_HYBRID_NAMES)
    assert float(auto["vmax"]) == float(explicit["vmax"]) > 0.0

    # A unitless axis that declares model level numbers is not the pressure under a name
    # from the pressure list.
    number = {"standard_name": "model_level_number", "positive": "down"}
    numbered = _hybrid_grid(xr, p_name="P_AIR").assign_coords(
        lev=("lev", np.arange(1, fx.p.size + 1), number)
    )
    expected = xr_pi.potential_intensity(numbered, p="P_AIR", **_HYBRID_NAMES)["vmax"].values
    for assume in (False, True):
        names = {**_HYBRID_NAMES, "assume_si_units": assume}
        assert xr_pi.identify_dataset_variables(numbered, **names)["p"].name == "P_AIR"
        out = xr_pi.potential_intensity(numbered, **names)
        np.testing.assert_array_equal(out["vmax"].values, expected)


def test_xarray_declared_level_axis_wins_whatever_its_length_or_labels():
    """One level, or string labels, do not hand the soundings to the column dimension."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    fx = SOUNDING_FIXTURES["example"]
    coords = {"lev": ("lev", fx.p / 100.0, {"units": "hPa", "axis": "Z"})}
    ds = _scalar_surface_grid(xr, ("column", "lev"), coords)
    named = {"p": "PMID", **_HYBRID_NAMES}
    expected = xr_pi.potential_intensity(ds, **named)["vmax"]
    assert expected.dims == ("column",) and expected.values[0] != expected.values[1]

    unphysical = int(tcpyPI.PotentialIntensityStatus.UNPHYSICAL_INPUT)
    out = xr_pi.potential_intensity(ds.isel(lev=[0]), **named)
    assert out["vmax"].dims == ("column",) and np.all(np.isnan(out["vmax"].values))
    assert out["status"].values.tolist() == [unphysical, unphysical]

    labels = [f"L{i:03d}" for i in range(fx.p.size)]
    for attrs in ({"axis": "Z"}, {}):  # declared by CF, and by the name "lev" alone
        labelled = ds.assign_coords(lev=("lev", labels, attrs))
        out = xr_pi.potential_intensity(labelled, **named)
        np.testing.assert_array_equal(out["vmax"].values, expected.values)

    # Nothing declares either dimension: an error, not winds along the columns.
    bare = ds.drop_vars("lev").rename({"lev": "k"})
    for variant in (bare, bare.isel(k=[0]), bare.assign_coords(k=("k", labels))):
        with pytest.raises(ValueError, match="Could not uniquely determine vertical dimension"):
            xr_pi.potential_intensity(variant, **named)


class _Date:
    """Stands in for a ``cftime`` date: an object-dtype label that is not a string."""

    def __init__(self, day):
        self.year, self.month, self.day, self.calendar = 2000, 1, day, "noleap"


def test_xarray_one_level_of_columns_is_not_read_as_a_sounding():
    """``isel(lev=0)`` leaves 1-D fields along the columns: that dimension is not vertical."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    fx = SOUNDING_FIXTURES["example"]
    hybrid = {"units": "hPa", "axis": "Z", "formula_terms": "a: hyam b: hybm p0: P0 ps: PS"}
    lat = ("lat", [10.0, 12.0], {"units": "degrees_north", "axis": "Y"})
    named = {"p": "PMID", **_HYBRID_NAMES}
    refused = "cannot be the vertical dimension"

    # Along a declared latitude, with scalar surface fields and with surface fields on it.
    ds = _scalar_surface_grid(
        xr, ("lat", "lev"), {"lat": lat, "lev": ("lev", fx.p / 100.0, hybrid)}
    )
    on_lat = ds.assign(sst=("lat", [fx.sst] * 2, {"units": "K"}))
    for variant in (ds, on_lat):
        with pytest.raises(ValueError, match=refused):
            xr_pi.potential_intensity(variant.isel(lev=0), **named)
    # A surface pressure along latitude named as p is refused too.
    surface = ds.assign(P=("lat", [100_000.0, 90_000.0], {"units": "Pa"}))
    with pytest.raises(ValueError, match=refused):
        xr_pi.potential_intensity(surface, p="P", **_HYBRID_NAMES)

    # Along an undeclared dimension, the scalar level coordinate that isel leaves says it.
    columns = ds.drop_vars("lat").rename({"lat": "column"})
    with pytest.raises(ValueError, match="carries the scalar vertical coordinate 'lev'"):
        xr_pi.potential_intensity(columns.isel(lev=0), **named)
    surface = columns.assign(P=("column", [100_000.0, 90_000.0], {"units": "Pa"}))
    with pytest.raises(ValueError, match="'t' has the vertical dimension 'lev'"):
        xr_pi.potential_intensity(surface, p="P", **_HYBRID_NAMES)

    # Along time in a calendar NumPy lacks: object labels, units kept in the encoding.
    stamps = np.empty(2, dtype=object)
    stamps[:] = [_Date(1), _Date(2)]
    timed = _scalar_surface_grid(xr, ("time_counter", "k"), {"time_counter": stamps})
    timed["time_counter"].encoding["units"] = "days since 2000-01-01"
    for encoded in (True, False):
        if not encoded:
            del timed["time_counter"].encoding["units"]
        full = xr_pi.potential_intensity(timed, **named)
        assert full["vmax"].dims == ("time_counter",) and np.all(np.isfinite(full["vmax"].values))
        one = xr_pi.potential_intensity(timed.isel(k=[0]), **named)
        assert one["vmax"].dims == ("time_counter",) and np.all(np.isnan(one["vmax"].values))
        with pytest.raises(ValueError, match=refused):
            xr_pi.potential_intensity(timed.isel(k=0), **named)


def test_xarray_pressure_units_declare_the_vertical_axis():
    """CF: units of pressure identify a vertical coordinate; "reference" alone does not."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    fx = SOUNDING_FIXTURES["example"]
    profile = ("column", "k")
    ds = xr.Dataset(
        data_vars={
            "sst": ((), fx.sst, {"units": "K"}),
            "msl": ((), fx.msl, {"units": "Pa"}),
            "t": (profile, np.tile(fx.t, (2, 1)), {"units": "K"}),
            "q": (profile, np.tile(fx.r, (2, 1)), {"units": "kg/kg"}),
        },
        coords={"k": ("k", fx.p / 100.0, {"units": "hPa"})},
    )
    expected = xr_pi.potential_intensity(ds, p="k", **_HYBRID_NAMES)["vmax"]
    assert expected.dims == ("column",)
    with_surface = ds.assign(P=("column", [100_000.0, 90_000.0], {"units": "Pa"}))
    for variant in (ds, with_surface):
        assert xr_pi.identify_dataset_variables(variant, **_HYBRID_NAMES)["p"].name == "k"
        out = xr_pi.potential_intensity(variant, **_HYBRID_NAMES)
        np.testing.assert_array_equal(out["vmax"].values, expected.values)

    # An index into a "reference grid" is not a reference pressure, so not a level axis.
    index = {"long_name": "cell index in reference grid"}
    cells = _scalar_surface_grid(
        xr, ("gridpoint", "k"), {"gridpoint": ("gridpoint", [0, 1], index)}
    )
    named = {"p": "PMID", **_HYBRID_NAMES}
    with pytest.raises(ValueError, match="Could not uniquely determine vertical dimension"):
        xr_pi.potential_intensity(cells, **named)
    declared = cells.assign_coords(k=("k", np.arange(fx.p.size), {"axis": "Z"}))
    out = xr_pi.potential_intensity(declared, **named)
    assert out["vmax"].dims == ("gridpoint",) and out["vmax"].values[0] != out["vmax"].values[1]


def test_xarray_surface_pressure_does_not_settle_an_open_vertical():
    """With nothing declared, a pressure along the columns is not taken for the level axis."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    ds = _scalar_surface_grid(xr, ("profile", "nz"))
    values = ("profile", [100_000.0, 90_000.0])
    # Labelled as the surface pressure it is passed over, and the vertical stays open ...
    labelled = ds.assign(P=(*values, {"units": "Pa", "long_name": "surface pressure"}))
    assert xr_pi.identify_dataset_variables(labelled, **_HYBRID_NAMES)["p"].name == "PMID"
    with pytest.raises(ValueError, match="Could not uniquely determine vertical dimension"):
        xr_pi.potential_intensity(labelled, **_HYBRID_NAMES)
    # ... and unlabelled it is one of two pressures that point to different dimensions,
    # also when the level dimension has string labels or one level.
    unlabelled = ds.assign(P=(*values, {"units": "Pa"}))
    labels = [f"L{i:03d}" for i in range(ds.sizes["nz"])]
    for variant in (unlabelled, unlabelled.assign_coords(nz=labels), unlabelled.isel(nz=[0])):
        with pytest.raises(ValueError, match="Ambiguous 'p' candidates"):
            xr_pi.potential_intensity(variant, **_HYBRID_NAMES)
    # Declaring the level axis settles both.
    for variant in (labelled, unlabelled):
        declared = variant.assign_coords(nz=("nz", np.arange(ds.sizes["nz"]), {"axis": "Z"}))
        out = xr_pi.potential_intensity(declared, **_HYBRID_NAMES)
        assert out["vmax"].dims == ("profile",) and out["vmax"].values[0] != out["vmax"].values[1]


def test_xarray_near_surface_humidity_is_not_the_humidity_profile():
    """CMIP ``huss`` shares the columns of ``hus`` but not the level axis of ``t``."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    fx = SOUNDING_FIXTURES["example"]
    coords = {
        "lev": ("lev", fx.p / 100.0, {"units": "hPa", "axis": "Z", "formula_terms": "a: b"}),
        "lat": ("column", [10.0, 12.0], {"units": "degrees_north"}),
    }
    air_pressure = {"units": "Pa", "standard_name": "air_pressure"}
    ds = _scalar_surface_grid(xr, ("column", "lev"), coords, p_attrs=air_pressure)
    specific = {"units": "kg/kg", "standard_name": "specific_humidity"}
    ds = ds.rename({"q": "hus"})
    ds["hus"].attrs = specific
    names = {"sst": "sst", "msl": "msl", "t": "t"}
    expected = xr_pi.potential_intensity(ds, **names)["vmax"].values
    with_huss = ds.assign(huss=("column", [0.018, 0.017], specific))
    found = xr_pi.identify_dataset_variables(with_huss, **names)
    assert (found["humidity"].name, found["humidity_kind"]) == ("hus", "specific_humidity")
    out = xr_pi.potential_intensity(with_huss, **names)
    np.testing.assert_array_equal(out["vmax"].values, expected)


def test_humidity_uses_the_declared_quantity_before_grib_and_variable_aliases():
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    grid = _hybrid_grid(xr)
    expected = xr_pi.potential_intensity(grid, mixing_ratio="q")
    grid.q.attrs.update(GRIB_cfName="humidity_mixing_ratio", GRIB_shortName="q")
    xr.testing.assert_identical(xr_pi.potential_intensity(grid), expected)

    grid.q.attrs["GRIB_cfName"] = "relative_humidity"
    with pytest.raises(ValueError, match="humidity"):
        xr_pi.identify_dataset_variables(grid)
    grid.q.attrs.update(
        standard_name="mass_fraction_of_cloud_ice_in_air", GRIB_cfName="specific_humidity"
    )
    with pytest.raises(ValueError, match="humidity"):
        xr_pi.identify_dataset_variables(grid)

    grid.q.attrs["standard_name"] = "humidity_mixing_ratio"
    xr.testing.assert_identical(xr_pi.potential_intensity(grid), expected)


def test_humidity_discovery_survives_quantifying_and_dequantifying():
    xr = pytest.importorskip("xarray")
    pint = pytest.importorskip("pint")
    pytest.importorskip("pint_xarray")
    import tcpyPI.xarray as xr_pi

    reg = pint.UnitRegistry(force_ndarray_like=True)
    grid = _hybrid_grid(xr)
    expected = xr_pi.potential_intensity(grid, mixing_ratio="q")
    for units, scale in (
        ("kg/kg", 1),
        ("g / kg", 1e3),
        ("mg/kg", 1e6),
        ("ug/kg", 1e9),
        ("percent", 100),
    ):
        ds = grid.assign(q=grid.q * scale)
        ds.q.attrs = {"units": units, "GRIB_shortName": "q"}
        quantified = ds.pint.quantify(unit_registry=reg)
        for variant in (ds, quantified, quantified.pint.dequantify()):
            if units == "kg/kg":
                assert (
                    xr_pi.identify_dataset_variables(variant)["humidity_kind"]
                    == "specific_humidity"
                )
            else:
                with pytest.raises(ValueError, match="humidity"):
                    xr_pi.identify_dataset_variables(variant)

            variant.q.attrs["standard_name"] = "humidity_mixing_ratio"
            if units == "percent":
                with pytest.raises(ValueError, match="humidity"):
                    xr_pi.identify_dataset_variables(variant)
                continue
            result = xr_pi.potential_intensity(variant)
            if variant is quantified:
                result = result.pint.dequantify()
            xr.testing.assert_allclose(result, expected)


def test_xarray_grib_humidity_accepts_udunits_dot_multiplication():
    """A bare GRIB ``q`` is specific humidity in ``kg.kg-1`` as in ``kg kg-1``."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    ds = _hybrid_grid(xr, p_name="P_AIR")
    names = {"sst": "sst", "msl": "msl", "t": "t"}
    results = []
    for units in ("kg kg-1", "kg.kg-1"):
        ds["q"].attrs = {"units": units, "GRIB_shortName": "q"}
        found = xr_pi.identify_dataset_variables(ds, **names)
        assert (found["humidity"].name, found["humidity_kind"]) == ("q", "specific_humidity")
        results.append(xr_pi.potential_intensity(ds, **names)["vmax"].values)
    np.testing.assert_array_equal(results[0], results[1])
    ds["q"].attrs = {"units": "g.kg-1", "GRIB_shortName": "q"}  # not unambiguous kg/kg
    with pytest.raises(ValueError, match="humidity"):
        xr_pi.identify_dataset_variables(ds, **names)


def test_xarray_auxiliary_coordinates_tell_columns_from_levels(tmp_path):
    """The position, time or identifier of each profile makes its dimension run over columns."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    fx = SOUNDING_FIXTURES["example"]
    named = {"p": "PMID", **_HYBRID_NAMES}
    refused = "cannot be the vertical dimension"
    stamps = np.array(["2020-01-01", "2020-01-02"], "M8[ns]")
    latitude = ("profile", [10.0, 12.0], {"units": "degrees_north"})
    bare = _scalar_surface_grid(xr, ("profile", "nz"))
    with pytest.raises(ValueError, match="Could not uniquely determine vertical dimension"):
        xr_pi.potential_intensity(bare, **named)
    declared = bare.assign_coords(nz=("nz", np.arange(fx.p.size), {"axis": "Z"}))
    expected = xr_pi.potential_intensity(declared, **named)["vmax"].values
    assert expected[0] != expected[1]
    for coords in (
        {"lat": latitude, "time": ("profile", stamps)},
        {"lat": latitude},
        {"launch": ("profile", stamps)},
        {"profile_id": ("profile", [7, 8], {"cf_role": "profile_id"})},
    ):
        ds = bare.assign_coords(coords)
        for names in (named, _HYBRID_NAMES):
            out = xr_pi.potential_intensity(ds, **names)
            assert out["vmax"].dims == ("profile",), list(coords)
            np.testing.assert_array_equal(out["vmax"].values, expected, err_msg=str(list(coords)))
        # A pressure of each profile does not turn the profiles into levels ...
        station = ds.assign(pres=("profile", [100_000.0, 90_000.0], {"units": "Pa"}))
        assert xr_pi.identify_dataset_variables(station, **_HYBRID_NAMES)["p"].name == "PMID"
        # ... and one level of them is not a sounding.
        for names in (named, _HYBRID_NAMES):
            with pytest.raises(ValueError, match=refused):
                xr_pi.potential_intensity(ds.isel(nz=0), **names)

    # A station time series at one level (CF timeSeries), also reopened from its file.
    record = xr.Dataset(
        data_vars={
            "sst": ((), fx.sst, {"units": "K"}),
            "msl": ((), fx.msl, {"units": "Pa"}),
            "t": ("record", fx.t[:2], {"units": "K"}),
            "q": ("record", fx.r[:2], {"units": "kg/kg"}),
            "pressure": ("record", fx.p[:2], {"units": "Pa", "standard_name": "air_pressure"}),
        },
        coords={
            "time": ("record", stamps, {"axis": "T", "standard_name": "time"}),
            "station": ((), "S1", {"cf_role": "timeseries_id"}),
        },
        attrs={"featureType": "timeSeries"},
    )
    profile_id = ("record", [7, 8], {"cf_role": "profile_id"})
    variants = {
        "in memory": record,
        "profiles": record.drop_vars("time").assign_coords(profile_id=profile_id),
    }
    if importlib.util.find_spec("h5netcdf") is not None:
        record.to_netcdf(tmp_path / "series.nc", engine="h5netcdf")
        variants["reopened"] = xr.open_dataset(tmp_path / "series.nc", engine="h5netcdf").load()
    for variant in variants.values():
        with pytest.raises(ValueError, match=refused):
            xr_pi.potential_intensity(variant, **_HYBRID_NAMES)

    # CF axis="Z" on an auxiliary coordinate declares its dimension, as it does on the index ...
    upward = {"units": "m", "axis": "Z", "positive": "up"}
    marked = bare.assign_coords(altitude=("nz", np.linspace(0.0, 3.0e4, fx.p.size), upward))
    for variant in (marked, marked.swap_dims(nz="altitude")):
        out = xr_pi.potential_intensity(variant, **named)
        np.testing.assert_array_equal(out["vmax"].values, expected)
    # ... but the altitude of each station, beside its latitude, does not make stations levels.
    stations = bare.assign_coords(alt=("profile", [5.0, 900.0], upward), lat=latitude)
    out = xr_pi.potential_intensity(stations, **named)
    np.testing.assert_array_equal(out["vmax"].values, expected)
    # The drift of a sonde along its declared level axis leaves that axis vertical.
    n_lev = fx.p.size
    drift = {
        "lat": ("altitude", np.linspace(10.0, 10.5, n_lev), {"units": "degrees_north"}),
        "time": ("altitude", stamps[0] + np.arange(n_lev) * np.timedelta64(10, "s")),
    }
    sonde = marked.swap_dims(nz="altitude").isel(profile=1).assign_coords(drift)
    assert float(xr_pi.potential_intensity(sonde, **named)["vmax"]) == expected[1]


def test_xarray_scalar_surface_and_reference_pressures_are_not_levels():
    """A scalar ``P0`` or ``PS`` sits on every variable of a dataset; a kept level is a level."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    grid = _hybrid_grid(xr, p_attrs=_ON_HYBRID_LEVELS).drop_vars("lev").rename_dims(lev="k")
    named = {"p": "PMID", **_HYBRID_NAMES}
    expected = xr_pi.potential_intensity(grid, **named)["vmax"].values
    surface = {"units": "Pa", "standard_name": "surface_air_pressure"}
    scalars = {
        "P0": ((), 100_000.0, {"units": "Pa", "long_name": "reference pressure"}),
        "PS": ((), 100_000.0, surface),
        "pressure": ((), 101_325.0, {"units": "Pa", "long_name": "Mean sea level pressure"}),
        "PSFC": ((), 100_000.0, {"units": "Pa", "long_name": "Surface air pressure"}),
        "elevation": (
            (),
            10.0,
            {"units": "m", "standard_name": "surface_altitude", "positive": "up"},
        ),
    }
    for name, coord in scalars.items():
        ds = grid.assign_coords({name: coord})
        for names in (named, _HYBRID_NAMES):
            out = xr_pi.potential_intensity(ds, **names)
            np.testing.assert_array_equal(out["vmax"].values, expected, err_msg=name)
    # One sounding along an unlabelled dimension, with its surface pressure beside it.
    column = grid.isel(site=1).set_coords("PMID").assign_coords(PS=scalars["PS"])
    assert float(xr_pi.potential_intensity(column, **named)["vmax"]) == expected[1]

    # A level kept as a scalar says that the rest is one level: by units of pressure, by a
    # level name, or by CF axis="Z" as on the height of a 2 m field. Dropping it, or declaring
    # the vertical dimension, settles what the adapter cannot know.
    levels = {
        "pfull": ((), 1000.0, {"units": "hPa", "long_name": "ref full pressure level"}),
        "lev": ((), 0.99),
        "height": ((), 2.0, {"units": "m", "axis": "Z", "positive": "up"}),
    }
    axis = ("k", np.arange(grid.sizes["k"]), {"axis": "Z"})
    for name, coord in levels.items():
        ds = grid.assign_coords({name: coord})
        with pytest.raises(ValueError, match=f"scalar vertical coordinate '{name}'.*drop '{name}'"):
            xr_pi.potential_intensity(ds, **named)
        for settled in (ds.drop_vars(name), ds.assign_coords(k=axis)):
            out = xr_pi.potential_intensity(settled, **named)
            np.testing.assert_array_equal(out["vmax"].values, expected, err_msg=name)

    # The identifier and pressure units can still describe a surface quantity, even
    # when the barometer coordinate increases downwards.
    for attrs in (
        surface,
        {"units": "Pa", "long_name": "Surface air pressure"},
        {"units": "Pa", "long_name": "Surface air pressure", "positive": "down"},
        {"units": "Pa", "standard_name": "air_pressure_at_mean_sea_level", "positive": "down"},
    ):
        by_ps = _scalar_surface_grid(xr, ("ps", "k"), {"ps": ("ps", [100_000.0, 90_000.0], attrs)})
        with pytest.raises(ValueError, match="Could not uniquely determine vertical dimension"):
            xr_pi.potential_intensity(by_ps, **named)
        located = by_ps.assign_coords(latitude=("ps", [10.0, 12.0], {"units": "degrees_north"}))
        for names in (named, _HYBRID_NAMES):
            out = xr_pi.potential_intensity(located, **names)["vmax"]
            assert out.dims == ("ps",)
            np.testing.assert_array_equal(out.values, expected)

    # Level labels held as objects (numbers, names, None) are labels, not dates.
    for labels in (list(range(grid.sizes["k"])), [None] + ["L"] * (grid.sizes["k"] - 1)):
        labelled = grid.assign_coords(k=("k", np.array(labels, dtype=object)))
        out = xr_pi.potential_intensity(labelled, **named)
        np.testing.assert_array_equal(out["vmax"].values, expected)


def test_xarray_selecting_or_broadcasting_a_hybrid_column_reads_the_same_pressure():
    """Selecting a site, broadcasting it over time and concatenating it all read ``PMID``."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    lev_attrs = {"units": "hPa", "long_name": "hybrid pressure levels at layer midpoints"}
    ds = _hybrid_grid(xr, p_attrs=_ON_HYBRID_LEVELS, lev_attrs=lev_attrs)
    expected = xr_pi.potential_intensity(ds, p="PMID", **_HYBRID_NAMES)["vmax"].values
    assert expected[0] != expected[1]
    index = ("lev", np.arange(ds.sizes["lev"]))
    swapped = ds.assign_coords(model_level_number=index).swap_dims({"lev": "model_level_number"})
    stamps = np.array(["2020-01-01", "2020-01-02"], "M8[ns]")
    for layout in (ds, swapped, swapped.reset_coords("lev")):
        for site in (0, 1):
            one = layout.isel(site=site)
            series = one.assign(
                t=one["t"].expand_dims(time=stamps), q=one["q"].expand_dims(time=stamps)
            )
            # Concatenating and expanding broadcast every variable, the nominal axis included.
            joined = xr.concat([one, one], dim="time", data_vars="all")
            expanded = one.expand_dims(time=[0, 1])
            for column in (one, layout.isel(site=[site]), series, joined, expanded):
                found = xr_pi.identify_dataset_variables(column, **_HYBRID_NAMES)
                assert found["p"].name == "PMID"
                out = xr_pi.potential_intensity(column, **_HYBRID_NAMES)["vmax"].values
                assert np.all(out == expected[site])
    # "Pressure on / at ..." names a pressure field as "air pressure" does, in any rank.
    for long_name in ("Pressure on hybrid levels", "pressure at hybrid level midpoints"):
        worded = _hybrid_grid(xr, p_attrs={"units": "Pa", "long_name": long_name})
        for column in (worded, worded.isel(site=1).drop_vars("lev")):
            assert xr_pi.identify_dataset_variables(column, **_HYBRID_NAMES)["p"].name == "PMID"


def test_xarray_one_dimensional_air_pressure_names_an_open_vertical():
    """Scalar surface fields over ``(column, k)``: a 1-D ``air_pressure`` along ``k`` settles it."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    fx = SOUNDING_FIXTURES["example"]
    air_pressure = {"units": "Pa", "standard_name": "air_pressure"}
    grid = _scalar_surface_grid(xr, ("column", "k")).drop_vars("PMID")
    grid = grid.assign(p_air=("k", fx.p, air_pressure))
    named = xr_pi.potential_intensity(grid, p="p_air", **_HYBRID_NAMES)["vmax"]
    assert named.dims == ("column",)
    assert xr_pi.identify_dataset_variables(grid, **_HYBRID_NAMES)["p"].name == "p_air"
    found = xr_pi.potential_intensity(grid, **_HYBRID_NAMES)["vmax"]
    np.testing.assert_array_equal(found.values, named.values)
    # One along each dimension leaves the choice open.
    both = grid.assign(p_column=("column", [100_000.0, 90_000.0], air_pressure))
    for dataset in (both, both.rename(p_column="pressure")):  # a name from the list hides none
        with pytest.raises(ValueError, match="Ambiguous 'p' candidates"):
            xr_pi.identify_dataset_variables(dataset, **_HYBRID_NAMES)


def test_xarray_humidity_of_other_stations_is_not_paired_with_the_profiles():
    """A humidity field with a dimension of its own is not the humidity of the columns of ``t``."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    fx = SOUNDING_FIXTURES["example"]
    specific = {"units": "kg/kg", "standard_name": "specific_humidity"}
    ds = _hybrid_grid(xr).rename(q="hus")
    ds["hus"].attrs = specific
    names = {"sst": "sst", "msl": "msl", "t": "t"}
    local = xr_pi.potential_intensity(ds, **names)["vmax"]
    assert local.dims == ("site",)
    remote = (("remote_station", "lev"), np.tile(0.9 * fx.r, (3, 1)), specific)
    both = ds.assign(specific_humidity=remote)
    assert xr_pi.identify_dataset_variables(both, **names)["humidity"].name == "hus"
    np.testing.assert_array_equal(
        xr_pi.potential_intensity(both, **names)["vmax"].values, local.values
    )
    only_remote = both.drop_vars("hus")
    with pytest.raises(ValueError, match="Could not uniquely auto-detect humidity"):
        xr_pi.potential_intensity(only_remote, **names)
    # Named, it is broadcast against the profiles as asked.
    out = xr_pi.potential_intensity(only_remote, specific_humidity="specific_humidity", **names)
    assert set(out["vmax"].dims) == {"site", "remote_station"}


def test_xarray_cf_feature_identifiers_tell_a_profile_from_a_time_series(tmp_path):
    """``cf_role`` says which of the two a dimension holds, whatever coordinate indexes it."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    fx = SOUNDING_FIXTURES["example"]
    n = fx.p.size
    air_pressure = {"units": "Pa", "standard_name": "air_pressure"}
    start = np.datetime64("2020-01-01", "ns")

    def dataset(dim, size, p_name, coords, **attrs):
        data_vars = {
            "sst": ((), fx.sst, {"units": "K"}),
            "msl": ((), fx.msl, {"units": "Pa"}),
            "t": (dim, fx.t[:size], {"units": "K"}),
            "q": (dim, fx.r[:size], {"units": "kg/kg"}),
            p_name: (dim, fx.p[:size], air_pressure),
        }
        return xr.Dataset(data_vars, coords=coords, attrs=attrs)

    reference = dataset("lev", n, "p_air", {})
    expected = float(xr_pi.potential_intensity(reference, p="p_air", **_HYBRID_NAMES)["vmax"])

    # The time series of a station: two days at one level are not a sounding, also when the
    # pressure measured on each day indexes them.
    station_coords = {
        "time": ("record", start + np.arange(2) * np.timedelta64(1, "D"), {"axis": "T"}),
        "station_id": ((), "ST01", {"cf_role": "timeseries_id"}),
    }
    station = dataset("record", 2, "P_AIR", station_coords, featureType="timeSeries")
    variants = [station, station.set_coords("P_AIR").swap_dims(record="P_AIR")]
    indexed_station = variants[1]
    pressure_index = indexed_station.P_AIR.assign_attrs(positive="down")
    variants.extend(
        [
            indexed_station.assign_coords(P_AIR=pressure_index),
            indexed_station.assign_coords(
                profile=("P_AIR", ["P1", "P2"], {"cf_role": "profile_id"})
            ),
            indexed_station.reset_coords("station_id"),
            indexed_station.drop_vars("station_id"),  # featureType and the time remain
        ]
    )
    if importlib.util.find_spec("h5netcdf") is not None:
        variants[1].to_netcdf(tmp_path / "station.nc", engine="h5netcdf")
        variants.append(xr.open_dataset(tmp_path / "station.nc", engine="h5netcdf").load())
    for variant in variants:
        with pytest.raises(ValueError, match="cannot be the vertical dimension"):
            xr_pi.potential_intensity(variant, p="P_AIR", **_HYBRID_NAMES)
        with pytest.raises(ValueError, match="Could not uniquely identify 'p'"):
            xr_pi.potential_intensity(variant, **_HYBRID_NAMES)

    # One identified profile: the time and the latitude along it are the drift of the sonde.
    drift = {
        "alt": ("obs", np.linspace(10.0, 16_000.0, n), {"units": "m", "axis": "Z"}),
        "time": ("obs", start + np.arange(n) * np.timedelta64(10, "s")),
        "lat": ("obs", 10.0 + 0.001 * np.arange(n), {"units": "degrees_north"}),
        "profile_id": ((), "P1", {"cf_role": "profile_id"}),
    }
    sonde = dataset("obs", n, "air_pressure", drift, featureType="profile")
    by_pressure = sonde.set_coords("air_pressure").swap_dims(obs="air_pressure")
    for variant in (sonde, sonde.swap_dims(obs="alt"), by_pressure, sonde.drop_vars("alt")):
        for names in ({"p": "air_pressure", **_HYBRID_NAMES}, _HYBRID_NAMES):
            assert float(xr_pi.potential_intensity(variant, **names)["vmax"]) == expected

    # A single profile identifier can also label an ensemble. Member pressures at
    # one level do not constitute a second sounding.
    members = dataset(
        "record",
        2,
        "p_air",
        {
            "profile_id": ((), "P1", {"cf_role": "profile_id"}),
            "member": ("record", [0, 1], {"standard_name": "realization"}),
        },
    )
    for variant in (members, members.set_coords("p_air").swap_dims(record="p_air")):
        with pytest.raises(ValueError, match="cannot be the vertical dimension"):
            xr_pi.potential_intensity(variant, p="p_air", **_HYBRID_NAMES)

    # Without the identifier those coordinates read as the stations or records of a table,
    # and the error says how to declare the profile.
    unlabelled = sonde.drop_vars("profile_id")
    with pytest.raises(ValueError, match="make that pressure its index with swap_dims"):
        xr_pi.potential_intensity(unlabelled, p="air_pressure", **_HYBRID_NAMES)
    indexed = by_pressure.drop_vars("profile_id")
    assert float(xr_pi.potential_intensity(indexed, **_HYBRID_NAMES)["vmax"]) == expected


def test_xarray_cf_ragged_samples_are_not_one_sounding():
    """A count or an instance index identifies the boundary between two profiles."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    fx = SOUNDING_FIXTURES["example"]
    n = len(fx.p)
    ds = xr.Dataset(
        {
            "sst": ((), fx.sst, {"units": "K"}),
            "msl": ((), fx.msl, {"units": "Pa"}),
            "t": ("obs", np.tile(fx.t, 2), {"units": "K"}),
            "mixing_ratio": ("obs", np.tile(fx.r, 2), {"units": "kg/kg"}),
            "p_air": (
                "obs",
                np.r_[fx.p, 0.997 * fx.p],
                {"units": "Pa", "standard_name": "air_pressure"},
            ),
        },
        coords={"profile_id": ("profile", ["A", "B"], {"cf_role": "profile_id"})},
        attrs={"featureType": "profile"},
    )
    indexed = ds.assign(
        profile_index=("obs", np.repeat([0, 1], n), {"instance_dimension": "profile"})
    )
    indexed = indexed.sortby("p_air", ascending=False)
    contiguous = ds.isel(obs=[0, n]).assign(
        row_size=("profile", [1, 1], {"sample_dimension": "obs"})
    )
    for sample in (indexed, contiguous):
        for named in ({}, {"t": "t", "p": "p_air", "mixing_ratio": "mixing_ratio"}):
            with pytest.raises(ValueError, match="identify 't'|cannot be the vertical dimension"):
                xr_pi.potential_intensity(sample, **named)

    # Individual DataArrays retain an indexed ragged mapping when it is a coordinate.
    arrays = indexed.set_coords("profile_index")
    with pytest.raises(ValueError, match="cannot be the vertical dimension"):
        xr_pi.potential_intensity(
            sst=arrays.sst,
            msl=arrays.msl,
            t=arrays.t,
            p=arrays.p_air,
            mixing_ratio=arrays.mixing_ratio,
        )

    # A single instance's samples still form a valid sounding.
    for i in range(2):
        one = ds.isel(profile=[i], obs=slice(i * n, (i + 1) * n))
        expected = xr_pi.potential_intensity(one)
        assert expected.status.item() == 0
        packed = one.assign(row_size=("profile", [n], {"sample_dimension": "obs"}))
        xr.testing.assert_identical(xr_pi.potential_intensity(packed), expected)

    # A ragged list of columns can itself carry complete profiles along an independent axis.
    columns = _scalar_surface_grid(xr, ("obs", "lev"))
    columns["count"] = ("station", [1, 1], {"sample_dimension": "obs"})
    out = xr_pi.potential_intensity(columns, **_HYBRID_NAMES)
    assert out.vmax.dims == ("obs",) and np.all(out.status.values == 0)


def test_xarray_discovery_reads_no_chunk_of_a_lazy_coordinate():
    """Building the graph must not compute the labels of a Dask-backed identifier."""
    xr = pytest.importorskip("xarray")
    dask = pytest.importorskip("dask")
    dask_array = pytest.importorskip("dask.array")
    import tcpyPI.xarray as xr_pi

    reads = []

    def chunk(label):
        reads.append(label)
        return np.array([label], dtype=object)

    labels = dask_array.concatenate(
        [
            dask_array.from_delayed(dask.delayed(chunk)(label), (1,), dtype=object)
            for label in ("a", "b")
        ]
    )
    grid = _scalar_surface_grid(xr, ("record", "k"))
    expected = xr_pi.potential_intensity(grid.rename(record="site"), p="PMID", **_HYBRID_NAMES)
    for attrs in ({"cf_role": "profile_id"}, {}):
        lazy = grid.assign_coords(station_id=("record", labels, attrs))
        if not attrs:  # nothing declares the columns: the caller does
            lazy = lazy.assign_coords(k=("k", np.arange(grid.sizes["k"]), {"axis": "Z"}))
        assert xr_pi.identify_dataset_variables(lazy, **_HYBRID_NAMES)["p"].name == "PMID"
        out = xr_pi.potential_intensity(lazy, **_HYBRID_NAMES)
        assert reads == []
        np.testing.assert_array_equal(out["vmax"].values, expected["vmax"].values)


def test_xarray_a_named_t_on_one_level_or_on_labelled_levels_finds_the_same_fields():
    """The pressure and the humidity found do not depend on the length or labels of the axis."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    fx = SOUNDING_FIXTURES["example"]
    specific = {"units": "kg/kg", "standard_name": "specific_humidity"}
    names = {"sst": "sst", "msl": "msl", "t": "t"}
    grid = _hybrid_grid(xr, p_attrs=_ON_HYBRID_LEVELS).drop_vars("lev").rename(lev="k", q="hus")
    grid["hus"].attrs = specific
    grid = grid.assign(
        P=("site", [100_000.0, 90_000.0], {"units": "Pa"}),  # an unlabelled surface pressure
        huss=("site", [0.018, 0.017], specific),
    )
    expected = xr_pi.potential_intensity(grid, **names)["vmax"].values
    assert expected[0] != expected[1]
    labelled = grid.assign_coords(k=[f"L{i:02d}" for i in range(grid.sizes["k"])])
    for variant in (grid, labelled, grid.isel(k=[0]), labelled.isel(k=[0])):
        found = xr_pi.identify_dataset_variables(variant, **names)
        assert (found["p"].name, found["humidity"].name) == ("PMID", "hus")
        out = xr_pi.potential_intensity(variant, **names)["vmax"].values
        if variant.sizes["k"] == 1:  # one level is not a sounding
            assert np.all(np.isnan(out))
        else:
            np.testing.assert_array_equal(out, expected)

    # A column dimension that the scalar surface fields omit cannot outrank the level
    # axis, even if a shared humidity profile and pressure vector only carry that axis.
    columns = _scalar_surface_grid(xr, ("column", "lev")).drop_vars(["PMID", "q"])
    columns["p_air"] = ("lev", fx.p, {"units": "Pa", "standard_name": "air_pressure"})
    columns["hus"] = ("lev", fx.r, specific)
    for variant in (
        columns,
        columns.assign_coords(lev=[f"L{i}" for i in range(fx.p.size)]),
        columns.isel(lev=[0]),
    ):
        found = xr_pi.identify_dataset_variables(variant, **names)
        assert (found["p"].name, found["humidity"].name) == ("p_air", "hus")
        expected_output = xr_pi.potential_intensity(
            variant, p="p_air", specific_humidity="hus", **names
        )
        xr.testing.assert_identical(xr_pi.potential_intensity(variant, **names), expected_output)

    # A pressure axis that declares itself is still the pressure when one level is left.
    axis = {"units": "Pa", "standard_name": "air_pressure", "axis": "Z"}
    isobaric = grid.drop_vars(["PMID", "P"]).rename(k="z").assign_coords(z=("z", fx.p, axis))
    for variant in (isobaric, isobaric.isel(z=[0])):
        assert xr_pi.identify_dataset_variables(variant, **names)["p"].name == "z"


def test_xarray_grib2_general_vertical_layer_is_a_level_dimension():
    """A merged cfgrib dataset on ``generalVerticalLayer`` solves as the sequence of its parts."""
    xr = pytest.importorskip("xarray")
    import tcpyPI.xarray as xr_pi

    layers = {"units": "1", "long_name": "general vertical layer"}
    ds = _hybrid_grid(xr, lev_attrs=layers).rename(lev="generalVerticalLayer")
    above_ground = ((), 2.0, {"units": "m", "positive": "up", "standard_name": "height"})
    surface = ds[["sst", "msl"]].assign_coords(heightAboveGround=above_ground)
    levels = ds[["t", "q", "PMID"]]
    expected = xr_pi.potential_intensity(ds, p="PMID", **_HYBRID_NAMES)["vmax"].values
    for data in ([surface, levels], xr.merge([surface, levels])):
        out = xr_pi.potential_intensity(data, **_HYBRID_NAMES)
        np.testing.assert_array_equal(out["vmax"].values, expected)


def test_cf_unit_lookup_accepts_udunits_dot_multiplication():
    """UDUNITS writes products with a dot: ``kg.kg-1``, ``N.m-2``."""
    from tcpyPI.units import cf_unit_is_humidity_ratio, cf_unit_is_pressure
    from tcpyPI.units import resolve_cf_affine_conversion as resolve

    assert cf_unit_is_humidity_ratio("kg.kg-1") and cf_unit_is_pressure("N.m-2")
    assert cf_unit_is_humidity_ratio("kg/kg (kg kg-1)", unscaled_only=True)
    assert resolve("g kg**-1 (g / kg)", "humidity_ratio", "q") == (1e-3, 0.0)
    assert not cf_unit_is_humidity_ratio("g kg-1 (kg/kg)")
    assert resolve("g.kg-1", "humidity_ratio", "q") == resolve("g kg-1", "humidity_ratio", "q")
    assert not cf_unit_is_pressure("1.e2 Pa")


def test_pint_fallback_reads_udunits_products_and_exponents():
    """Units outside the built-in table may be written ``mg.kg-1`` as well as ``mg/kg``."""
    pytest.importorskip("pint")
    from tcpyPI.units import cf_unit_is_humidity_ratio
    from tcpyPI.units import resolve_cf_affine_conversion as resolve

    for other in ("kg/(", "m/m", "percent", "radian", "unknown/kg"):
        assert not cf_unit_is_humidity_ratio(other)
    for spelling in ("mg/kg", "mg.kg-1", "mg kg-1"):
        assert cf_unit_is_humidity_ratio(spelling)
        assert resolve(spelling, "humidity_ratio", "q") == pytest.approx((1.0e-6, 0.0))
    for spelling in ("kg.m-1.s-2", "kg m-1 s-2"):
        assert resolve(spelling, "pressure", "p") == pytest.approx((1.0, 0.0))
    assert resolve("dyn cm-2", "pressure", "p") == pytest.approx((0.1, 0.0))
    assert resolve("inH2O", "pressure", "p")[0] == pytest.approx(249.0, rel=1e-2)
    with pytest.raises(ValueError, match="not convertible"):
        resolve("kg.m-3", "pressure", "p")


def test_readme_sample_quickstart_runs_verbatim():
    """Verify the README xarray quickstart snippet on bundled data/sample_data.nc."""
    from pathlib import Path

    xr = pytest.importorskip("xarray")
    sample_path = Path(__file__).resolve().parent.parent / "data" / "sample_data.nc"
    if not sample_path.exists():
        pytest.skip("data/sample_data.nc not present.")

    with xr.open_dataset(sample_path) as ds:
        sub = ds.isel(lat=slice(30, 36), lon=slice(0, 6)).load()
    sample_pi = tcpyPI.xarray.potential_intensity(
        sub, sst="sst", msl="msl", p="p", t="t", mixing_ratio="q"
    )
    assert "vmax" in sample_pi and "status" in sample_pi
