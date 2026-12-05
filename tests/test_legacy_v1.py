"""Tests for isolated ``tcpyPI.legacy`` v1 shims, root deprecation stubs, and #107 baseline."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

import tcpyPI
from fixtures import SOUNDING_FIXTURES
from tcpyPI import PIOptions, PIStatus, potential_intensity
from tcpyPI.legacy import (
    cape,
    log_decompose_pi,
    pi,
    pi_log_decomposition,
    solve_temperature_from_entropy,
    utilities,
)


def test_root_namespace_excludes_v1_symbols_and_gives_helpful_migration_errors():
    for sym in ("pi", "cape", "log_decompose_pi", "pi_log_decomposition"):
        assert sym not in tcpyPI.__all__
        with pytest.deprecated_call(match="tcpyPI.legacy"):
            stub = getattr(tcpyPI, sym)
        with pytest.raises(TypeError, match=f"from tcpyPI.legacy import {sym}"):
            stub(30.0, 1010.0)


def test_legacy_pi_and_cape_emit_deprecation_warnings_and_preserve_v1_units():
    fx = SOUNDING_FIXTURES["example"]
    sstc = fx.sst - 273.15
    msl_hpa = fx.msl / 100.0
    p_hpa = fx.p / 100.0
    tc = fx.t - 273.15
    r_gkg = fx.r * 1000.0

    with pytest.deprecated_call(match="deprecated"):
        vmax, pmin, ifl, t0, otl = pi(sstc, msl_hpa, p_hpa, tc, r_gkg)

    res_v2 = potential_intensity(
        sst=fx.sst,
        msl=fx.msl,
        p=fx.p,
        t=fx.t,
        mixing_ratio=fx.r,
        options=PIOptions(
            sst_min=278.15,
            p_rmw_min=40_000.0,
            missing_upper_humidity="zero",
        ),
    )
    assert ifl == 1
    assert math.isclose(vmax, res_v2.vmax, rel_tol=1e-13)
    assert math.isclose(pmin, res_v2.pmin / 100.0, rel_tol=1e-13)
    assert math.isclose(t0, res_v2.t_outflow, rel_tol=1e-13)
    assert math.isclose(otl, res_v2.p_outflow / 100.0, rel_tol=1e-13)

    # SST <= 5.0 C returns IFL=0 in v1 shim
    with pytest.deprecated_call():
        _, _, ifl_cold, _, _ = pi(5.0, msl_hpa, p_hpa, tc, r_gkg)
    assert ifl_cold == 0

    # Passing Kelvin to TC returns IFL=0 in v1 shim
    with pytest.deprecated_call():
        _, _, ifl_kelvin, _, _ = pi(sstc, msl_hpa, p_hpa, fx.t, r_gkg)
    assert ifl_kelvin == 0

    # Legacy cape() shim
    with pytest.deprecated_call(match="deprecated"):
        caped, tob, lnb, iflag = cape(fx.sst, fx.r[0], 1000.0, fx.t, fx.r, p_hpa)
    assert iflag == 1 and caped > 0.0 and 50.0 <= lnb <= 1000.0 and math.isfinite(tob)

    # Legacy solve_temperature_from_entropy() shim (hPa entropy offset)
    s_hpa = utilities.entropy_S(300.0, 0.02, 1000.0)
    with pytest.deprecated_call():
        tg, rg, s_flag = solve_temperature_from_entropy(s_hpa, 900.0, 0.02, 290.0)
    assert s_flag == 1 and 270.0 < tg < 305.0 and rg > 0.0


def test_legacy_log_decomposition_shims():
    fx = SOUNDING_FIXTURES["example"]
    with pytest.deprecated_call(match="pi_log_decomposition"):
        out = pi_log_decomposition(
            fx.sst - 273.15,
            fx.msl / 100.0,
            fx.p / 100.0,
            fx.t - 273.15,
            fx.r * 1000.0,
        )
    assert out["ifl"] == 1
    assert math.isclose(out["lnpi"], out["lneff"] + out["lndiseq"] + out["lnCKCD"], rel_tol=1e-13)

    with pytest.deprecated_call(match="log_decompose_pi"):
        lnpi, lneff, lndiseq, lnck = log_decompose_pi(
            np.array([0.0, 65.0]),
            np.array([300.0, 300.0]),
            np.array([200.0, 200.0]),
        )
    assert np.isnan(lnpi[0]) and np.isfinite(lneff[0]) and np.isnan(lndiseq[0])
    assert np.isclose(lnpi[1], lneff[1] + lndiseq[1] + lnck, rtol=1e-13)


def test_sample_dataset_population_vs_pr107_baseline():
    """Verify full-field MERRA-2 behavior (126,144 columns) against immutable PR #107 baseline."""
    xr = pytest.importorskip("xarray")
    sample_fn = Path("data/sample_data.nc")
    ref_fn = Path(__file__).resolve().parent / "data" / "pr107_merra2_baseline.npz"
    if not sample_fn.exists() or not ref_fn.exists():
        pytest.skip("Sample NetCDF dataset or PR #107 baseline fixture not present.")

    with xr.open_dataset(sample_fn) as ds_s:
        ds = ds_s.load()
    with np.load(ref_fn) as ref:
        ref_ifl = ref["ifl"]
        ref_vmax_ifl1 = ref["vmax_ifl1"].astype(np.float64)

    v2_v1opts = tcpyPI.xarray.potential_intensity(
        ds,
        sst="sst",
        msl="msl",
        p="p",
        t="t",
        mixing_ratio="q",
        options=PIOptions(sst_min=278.15, p_rmw_min=40_000.0, missing_upper_humidity="zero"),
    )

    v2_status = v2_v1opts["status"].values
    valid_107 = ref_ifl == 1
    assert int(np.sum(valid_107)) == ref_vmax_ifl1.size
    assert int(np.sum(valid_107)) > 25_000
    assert np.all(v2_status[valid_107] < 10)

    dv = np.abs(v2_v1opts["vmax"].values[valid_107] - ref_vmax_ifl1)
    assert float(np.median(dv)) < 0.005
    assert float(np.quantile(dv, 0.99)) < 0.25
    assert float(np.max(dv)) < 0.40

    v2_default = tcpyPI.xarray.potential_intensity(
        ds, sst="sst", msl="msl", p="p", t="t", mixing_ratio="q"
    )
    cold_ocean = (v2_status == int(PIStatus.COLD_SST)) & (v2_default["status"].values < 10)
    assert int(np.sum(cold_ocean)) > 20_000
