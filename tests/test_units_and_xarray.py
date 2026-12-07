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


def test_top_level_import_does_not_eagerly_import_xarray_or_pint():
    code = (
        "import sys, tcpyPI; "
        "assert 'xarray' not in sys.modules; "
        "assert 'pint_xarray' not in sys.modules"
    )
    import subprocess

    subprocess.run([sys.executable, "-c", code], check=True)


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
    # fail the Celsius heuristic on the single-cell chunk during .compute() (Astra R4 #3)!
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
    # without triggering 1D vertical-coordinate range inference (Astra R4 #6)!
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
        xr_pi.potential_intensity(
            sst=ds_sfc_sep10["sst"],
            msl=ds_msl_sep10["msl"],
            p=ds_pl_sep11.coords["isobaricInhPa"],
            t=ds_pl_sep11["t"],
            specific_humidity=ds_pl_sep11["q"],
        )

    # Scalar timestamp vs 1D indexed time dimension MUST also raise MergeError across BOTH
    # Dataset sequences and explicit DataArray calls unless dropped explicitly (Astra R5 #2)!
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
        xr_pi.potential_intensity(
            sst=ds_sfc_2t["sst"],
            msl=ds_sfc_2t["msl"],
            p=ds_pl_nov_scalar.coords["isobaricInhPa"],
            t=ds_pl_nov_scalar["t"],
            specific_humidity=ds_pl_nov_scalar["q"],
        )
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
    # represents the same date and MUST succeed, while mismatching dates raise (Astra R7 #3)!
    ds_sfc_1t = ds_sfc_2t.isel(time=[0])  # indexed time=['2024-09-10'] (size 1)
    ds_pl_sep10_scalar = ds_grib_pl.assign_coords(time=np.datetime64("2024-09-10"))
    for seq_1t in ([ds_sfc_1t, ds_pl_sep10_scalar], [ds_pl_sep10_scalar, ds_sfc_1t]):
        out_seq_1t = xr_pi.potential_intensity(seq_1t)
        assert out_seq_1t["vmax"].shape == (1, 1)
        assert np.isclose(float(out_seq_1t["vmax"].values.item()), ref_sh.vmax, rtol=1e-14)
    out_da_1t = xr_pi.potential_intensity(
        sst=ds_sfc_1t["sst"],
        msl=ds_sfc_1t["msl"],
        p=ds_pl_sep10_scalar.coords["isobaricInhPa"],
        t=ds_pl_sep10_scalar["t"],
        specific_humidity=ds_pl_sep10_scalar["q"],
    )
    assert out_da_1t["vmax"].shape == (1, 1)
    assert np.isclose(float(out_da_1t["vmax"].values.item()), ref_sh.vmax, rtol=1e-14)
    with pytest.raises(xr.MergeError, match="time"):
        xr_pi.potential_intensity([ds_sfc_1t, ds_pl_nov_scalar])
    with pytest.raises(xr.MergeError, match="time"):
        xr_pi.potential_intensity(
            sst=ds_sfc_1t["sst"],
            msl=ds_sfc_1t["msl"],
            p=ds_pl_nov_scalar.coords["isobaricInhPa"],
            t=ds_pl_nov_scalar["t"],
            specific_humidity=ds_pl_nov_scalar["q"],
        )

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
    # and honor exact CF specific_humidity on 'q' even when stored in 'g/kg' (Astra R4 #5)!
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
    # so potential_intensity raises ValueError instead of stamping 'hPa' (Astra R5 #3)!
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
