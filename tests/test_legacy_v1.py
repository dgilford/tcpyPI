"""Tests for isolated ``tcpyPI.legacy`` v1 shims, root deprecation stubs, and #107 baseline."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

import tcpyPI
from fixtures import SOUNDING_FIXTURES
from tcpyPI import PotentialIntensityOptions, PotentialIntensityStatus, potential_intensity
from tcpyPI._numba import NUMBA_DISABLED
from tcpyPI.legacy import (
    cape,
    log_decompose_pi,
    pi,
    pi_log_decomposition,
    solve_temperature_from_entropy,
    utilities,
)


def test_root_namespace_excludes_v1_symbols_and_gives_helpful_migration_errors():
    v1_callables = (
        "pi",
        "cape",
        "log_decompose_pi",
        "pi_log_decomposition",
        "solve_temperature_from_entropy",
    )
    v1_constants_and_utils = (
        "A",
        "ALV0",
        "B",
        "CL",
        "CPD",
        "CPV",
        "CPVMCL",
        "EPS",
        "RD",
        "RV",
        "b",
        "ptop",
        "Lv",
        "T_Ctok",
        "T_ktoC",
        "Trho",
        "e_pLCL",
        "entropy_S",
        "es_cc",
        "ev",
        "rv",
        "convert_lon_to180",
        "convert_lon_to360",
        "decompose_pi",
        "pi_diseq_resid",
        "pi_efficiency",
    )
    for sym in (*v1_callables, *v1_constants_and_utils):
        assert sym not in tcpyPI.__all__
        assert not hasattr(tcpyPI, sym)
        with pytest.raises(AttributeError, match="moved out of"):
            getattr(tcpyPI, sym)

    for sym in v1_callables:
        with pytest.raises(AttributeError, match=f"from tcpyPI.legacy import {sym}"):
            getattr(tcpyPI, sym)

    for sym in ("pi", "cape"):
        with pytest.raises(ImportError, match="cannot import name"):
            exec(f"from tcpyPI import {sym}", {})

    # Mixed-unit v1 constants are excluded from tcpyPI.constants and live in tcpyPI.legacy.constants
    for c_sym in ("ptop", "CPD", "A", "b"):
        assert not hasattr(tcpyPI.constants, c_sym)
        with pytest.raises(AttributeError, match=r"tcpyPI\.legacy\.constants"):
            getattr(tcpyPI.constants, c_sym)
    from tcpyPI.legacy.constants import CPD, ptop

    assert ptop == 50.0
    assert CPD == tcpyPI.EMANUEL_THERMO.cpd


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
        options=PotentialIntensityOptions(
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

    # Legacy cape() shim (including gross g/kg-as-g/g launch humidity rejection -> IFLAG=0)
    with pytest.deprecated_call(match="deprecated"):
        caped, tob, lnb, iflag = cape(fx.sst, fx.r[0], 1000.0, fx.t, fx.r, p_hpa)
    assert iflag == 1 and caped > 0.0 and 50.0 <= lnb <= 1000.0 and math.isfinite(tob)

    with pytest.deprecated_call(match="deprecated"):
        cape_bad, tob_bad, lnb_bad, iflag_bad = cape(fx.t[0], 0.5, p_hpa[0], fx.t, fx.r, p_hpa)
    assert cape_bad == 0.0 and math.isnan(tob_bad) and math.isnan(lnb_bad) and iflag_bad == 0

    # Legacy solve_temperature_from_entropy() shim (hPa entropy offset)
    s_hpa = utilities.entropy_S(300.0, 0.02, 1000.0)
    with pytest.deprecated_call():
        tg, rg, s_flag = solve_temperature_from_entropy(s_hpa, 900.0, 0.02, 290.0)
    assert s_flag == 1 and 270.0 < tg < 305.0 and rg > 0.0


def test_legacy_pi_miss_handle_subsurface_above_ptop_and_launch_humidity():
    """Verify documented legacy.pi missing-data handling (miss_handle=0/1, above-ptop, launch R)."""
    fx = SOUNDING_FIXTURES["example"]
    sstc = fx.sst - 273.15
    msl_hpa = fx.msl / 100.0
    p_hpa = fx.p / 100.0
    tc = fx.t - 273.15
    r_gkg = fx.r * 1000.0

    # 1. Subsurface NaNs: rejected (IFL=3) at miss_handle=1, rescued (IFL=1, finite pmin) at 0
    tc_sub = tc.copy()
    tc_sub[:2] = np.nan
    with pytest.deprecated_call():
        vm_rej, pm_rej, ifl_rej, _, _ = pi(sstc, msl_hpa, p_hpa, tc_sub, r_gkg, miss_handle=1)
    assert ifl_rej == 3 and math.isnan(vm_rej) and math.isnan(pm_rej)

    with pytest.deprecated_call():
        vm_ok, pm_ok, ifl_ok, to_ok, otl_ok = pi(sstc, msl_hpa, p_hpa, tc_sub, r_gkg, miss_handle=0)
    assert ifl_ok == 1 and vm_ok > 0.0 and math.isfinite(pm_ok) and math.isfinite(to_ok)
    assert math.isfinite(otl_ok)

    # 2. NaN temperature strictly above ptop (P < ptop) is discarded before missing check
    tc_abv = tc.copy()
    tc_abv[-1] = np.nan  # 50 hPa level is below ptop=100 hPa -> P < ptop!
    with pytest.deprecated_call():
        vm_pt, pm_pt, ifl_pt, _, _ = pi(
            sstc, msl_hpa, p_hpa, tc_abv, r_gkg, ptop=100.0, miss_handle=1
        )
    assert ifl_pt == 1 and vm_pt > 0.0 and math.isfinite(pm_pt)

    # 3. Missing launch-level humidity (R[first_valid] = NaN) returns IFL=3 even with miss_handle=0
    r_bad0 = r_gkg.copy()
    r_bad0[0] = np.nan
    for mh in (0, 1):
        with pytest.deprecated_call():
            vm_r0, pm_r0, ifl_r0, _, _ = pi(sstc, msl_hpa, p_hpa, tc, r_bad0, miss_handle=mh)
        assert ifl_r0 == 3 and math.isnan(vm_r0) and math.isnan(pm_r0)

    # 4. Negative mixing ratio (R < 0 at P >= ptop) returns IFL=0 with NaN outputs
    r_neg = r_gkg.copy()
    r_neg[10] = -1.5e-3  # -1.5e-6 kg/kg in g/kg
    with pytest.deprecated_call():
        vm_neg, pm_neg, ifl_neg, _, _ = pi(sstc, msl_hpa, p_hpa, tc, r_neg)
    assert ifl_neg == 0 and math.isnan(vm_neg) and math.isnan(pm_neg)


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


@pytest.mark.filterwarnings("error", "ignore::DeprecationWarning")
def test_legacy_shims_treat_masked_entries_as_missing():
    """The v1 shims read a masked scalar or entry as ``NaN``, not as the value under the mask."""
    fx = SOUNDING_FIXTURES["example"]
    sounding = (fx.p / 100.0, fx.t - 273.15, fx.r * 1000.0)
    sst_c, msl_hpa = fx.sst - 273.15, fx.msl / 100.0
    assert (
        pi(np.ma.array(sst_c, mask=True), msl_hpa, *sounding)[2]
        == pi(np.nan, msl_hpa, *sounding)[2]
    )
    assert (
        pi(sst_c, np.ma.array(msl_hpa, mask=True), *sounding)[2] == pi(sst_c, np.nan, *sounding)[2]
    )
    assert math.isnan(pi(np.ma.array(sst_c, mask=True), msl_hpa, *sounding)[0])

    vmax = np.ma.array([65.0, 70.0], mask=[False, True])
    sst_k, t0 = np.array([300.0, 300.0]), np.array([200.0, 200.0])
    lnpi = log_decompose_pi(vmax, sst_k, t0)[0]
    assert np.isfinite(lnpi[0]) and np.isnan(lnpi[1])


def test_sample_dataset_population_vs_pr107_baseline():
    """Verify full-field MERRA-2 behavior (126,144 columns) against immutable PR #107 baseline."""
    if NUMBA_DISABLED:
        pytest.skip("The full sample grid is impractical without Numba.")
    xr = pytest.importorskip("xarray")
    sample_fn = Path(__file__).resolve().parent.parent / "data" / "sample_data.nc"
    ref_fn = Path(__file__).resolve().parent / "data" / "pr107_merra2_baseline.npz"
    if not sample_fn.exists() or not ref_fn.exists():
        pytest.skip("Sample NetCDF dataset or PR #107 baseline fixture not present.")

    with xr.open_dataset(sample_fn) as ds_s:
        ds = ds_s.load()
    with np.load(ref_fn) as ref:
        ref_ifl = ref["ifl"]
        ref_vmax_ifl1 = ref["vmax_ifl1"].astype(np.float64)
        ref_pmin_ifl1 = ref["pmin_ifl1"].astype(np.float64)

    v2_v1opts = tcpyPI.xarray.potential_intensity(
        ds,
        sst="sst",
        msl="msl",
        p="p",
        t="t",
        mixing_ratio="q",
        options=PotentialIntensityOptions(
            sst_min=278.15, p_rmw_min=40_000.0, missing_upper_humidity="zero"
        ),
    )

    v2_status = v2_v1opts["status"].values
    valid_107 = ref_ifl == 1
    assert int(np.sum(valid_107)) == ref_vmax_ifl1.size == ref_pmin_ifl1.size
    assert int(np.sum(valid_107)) > 25_000
    assert np.all(v2_status[valid_107] < 10)

    dv = np.abs(v2_v1opts["vmax"].values[valid_107] - ref_vmax_ifl1)
    assert float(np.median(dv)) < 0.005
    assert float(np.quantile(dv, 0.99)) < 0.25
    assert float(np.max(dv)) < 0.40

    dp = np.abs(v2_v1opts["pmin"].values[valid_107] / 100.0 - ref_pmin_ifl1)
    assert float(np.median(dp)) < 0.005
    assert float(np.quantile(dp, 0.99)) < 0.60
    assert float(np.max(dp)) < 0.70

    # Zero-PI columns must preserve exact BE02 central pressure without inner-clamp drift!
    zero_pi_mask = ref_vmax_ifl1 == 0.0
    assert int(np.sum(zero_pi_mask)) == 834
    dp_zero = dp[zero_pi_mask]
    assert float(np.median(dp_zero)) < 1e-11
    assert float(np.quantile(dp_zero, 0.99)) < 1e-8
    assert float(np.max(dp_zero)) < 5e-4

    v2_default = tcpyPI.xarray.potential_intensity(
        ds, sst="sst", msl="msl", p="p", t="t", mixing_ratio="q"
    )
    cold_ocean = (v2_status == int(PotentialIntensityStatus.COLD_SST)) & (
        v2_default["status"].values < 10
    )
    assert int(np.sum(cold_ocean)) > 20_000
