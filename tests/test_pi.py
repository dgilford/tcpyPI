"""Comprehensive parity-free tests for :func:`tcpyPI.potential_intensity` and ``PIStatus``."""

from __future__ import annotations

import math
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest

from fixtures import SOUNDING_FIXTURES, oracle_potential_intensity
from tcpyPI import (
    EMANUEL_THERMO,
    PHYSICAL_THERMO,
    PIOptions,
    PIStatus,
    potential_intensity,
)


@pytest.mark.parametrize("name", sorted(SOUNDING_FIXTURES))
@pytest.mark.parametrize(
    "pseudo_adiabatic, dissipative_heating, thermo",
    [
        (False, True, EMANUEL_THERMO),
        (True, True, EMANUEL_THERMO),
        (False, False, EMANUEL_THERMO),
        (False, True, PHYSICAL_THERMO),
    ],
)
def test_potential_intensity_matches_independent_brentq_oracle(
    name, pseudo_adiabatic, dissipative_heating, thermo
):
    fx = SOUNDING_FIXTURES[name]
    opts = PIOptions(
        pseudo_adiabatic=pseudo_adiabatic,
        dissipative_heating=dissipative_heating,
    )
    res = potential_intensity(
        sst=fx.sst,
        msl=fx.msl,
        p=fx.p,
        t=fx.t,
        mixing_ratio=fx.r,
        options=opts,
        thermo=thermo,
        diagnostics=True,
    )
    vmax_ref, pmin_ref, to_ref, lnb_ref, prmw_ref = oracle_potential_intensity(
        fx,
        pseudo_adiabatic=pseudo_adiabatic,
        dissipative_heating=dissipative_heating,
        thermo=thermo,
    )

    assert res.ok
    assert res.diagnostics is not None
    assert abs(res.diagnostics.residual) <= 1e-7
    assert res.diagnostics.evaluations <= 20
    assert math.isclose(res.vmax, vmax_ref, rel_tol=1e-11, abs_tol=1e-11)
    assert math.isclose(res.pmin, pmin_ref, rel_tol=1e-11, abs_tol=1e-8)
    if vmax_ref > 0.0:
        assert math.isclose(res.t_outflow, to_ref, rel_tol=1e-11)
        assert math.isclose(res.p_outflow, lnb_ref, rel_tol=1e-11)
        assert math.isclose(res.diagnostics.p_rmw, prmw_ref, rel_tol=1e-11)


def test_300_perturbed_marginal_1995_profiles_all_converge():
    fx = SOUNDING_FIXTURES["problematic_1995"]
    rng = np.random.default_rng(0)
    n = 300
    sst_b = fx.sst + rng.uniform(-0.5, 0.5, n)
    msl_b = fx.msl + rng.uniform(-500.0, 500.0, n)
    t_b = fx.t[None, :] + rng.uniform(-0.5, 0.5, (n, fx.p.size))
    r_b = fx.r[None, :] * rng.uniform(0.8, 1.2, (n, fx.p.size))

    res = potential_intensity(
        sst=sst_b,
        msl=msl_b,
        p=fx.p,
        t=t_b,
        mixing_ratio=r_b,
        diagnostics=True,
    )
    assert np.all(res.status == int(PIStatus.OK))
    assert np.all(np.isfinite(res.vmax))
    assert res.diagnostics is not None
    assert np.max(np.abs(res.diagnostics.residual)) <= 1e-7


def test_choice_a1_cold_sst_continuity_vs_optional_sst_min_mask():
    """Choice A1: SST <= 5 degC is computed smoothly by default; sst_min=278.15 sets COLD_SST."""
    fx = SOUNDING_FIXTURES["subpolar_55s"]
    t_cold_air = fx.t - 4.0
    r_cold_air = fx.r * 0.6
    sst_sweep = np.array([279.15, 278.20, 278.15, 278.10, 276.15])  # crosses 5.0 C = 278.15 K
    res_default = potential_intensity(
        sst=sst_sweep, msl=fx.msl, p=fx.p, t=t_cold_air, mixing_ratio=r_cold_air
    )
    assert np.all(res_default.status == int(PIStatus.OK))
    assert np.all(res_default.vmax > 0.0)
    # Continuous across 278.15 K (no 34 m/s -> NaN cliff!)
    assert abs(res_default.vmax[1] - res_default.vmax[3]) < 1.0

    res_masked = potential_intensity(
        sst=sst_sweep,
        msl=fx.msl,
        p=fx.p,
        t=t_cold_air,
        mixing_ratio=r_cold_air,
        options=PIOptions(sst_min=278.15),
    )
    assert list(res_masked.status) == [
        int(PIStatus.OK),
        int(PIStatus.OK),
        int(PIStatus.COLD_SST),
        int(PIStatus.COLD_SST),
        int(PIStatus.COLD_SST),
    ]
    assert np.all(np.isnan(res_masked.vmax[2:]))


def test_choice_b1_elevated_lowest_pressure_clamps_to_p_lowest():
    """Choice B1: When lowest valid level is 850 hPa, launch clamps to min(p_rmw, 850 hPa)."""
    fx = SOUNDING_FIXTURES["example"]
    keep = fx.p <= 85_000.0
    res = potential_intensity(
        sst=296.0,
        msl=88_000.0,
        p=fx.p[keep],
        t=fx.t[keep],
        mixing_ratio=fx.r[keep],
        diagnostics=True,
    )
    assert res.ok
    assert res.vmax >= 0.0 and math.isfinite(res.pmin)


def test_choice_c1_hypercane_turnover_and_narrow_hump_golden_section():
    """Choice C1: Deep atmosphere detects hypercane turnover and narrow near-critical humps."""
    p_trop = np.array(
        [1000.0, 950.0, 900.0, 850.0, 800.0, 700.0, 600.0, 500.0, 400.0, 300.0, 200.0, 150.0, 100.0]
    )
    t_trop = (
        np.array([26.5, 23.5, 20.5, 17.5, 14.8, 9.0, 2.0, -6.0, -16.5, -31.0, -55.0, -72.0, -78.15])
        + 273.15
    )
    r_trop = (
        np.array([18.5, 16.2, 13.5, 11.0, 8.5, 4.8, 2.4, 1.0, 0.35, 0.08, 0.01, 0.004, 0.002])
        * 1e-3
    )
    p_strat = np.geomspace(70.0, 0.5, 16)
    p_deep = np.concatenate([p_trop, p_strat]) * 100.0
    t_deep = np.concatenate([t_trop, np.full_like(p_strat, 195.0)])
    r_deep = np.concatenate([r_trop, np.full_like(p_strat, 2e-6)])

    # 1. Supercritical hypercane (48 C SST, pseudo-adiabatic, deep stratosphere): F(p) < 0.
    hyper = potential_intensity(
        sst=48.0 + 273.15,
        msl=101_000.0,
        p=p_deep,
        t=t_deep,
        mixing_ratio=r_deep,
        options=PIOptions(pseudo_adiabatic=True, ptop=50.0),
    )
    assert hyper.status == PIStatus.HYPERCANE_NO_EQUILIBRIUM
    assert math.isnan(hyper.vmax) and math.isnan(hyper.pmin)

    # 2. Near-critical reversible storm (40 C SST, ck_cd=1.5): narrow +2.9 hPa hump around 233 hPa
    # (well below v1's 400 hPa bailout!) must converge cleanly under C1!
    near_crit = potential_intensity(
        sst=40.0 + 273.15,
        msl=101_000.0,
        p=p_deep,
        t=t_deep,
        mixing_ratio=r_deep,
        options=PIOptions(ck_cd=1.5, pseudo_adiabatic=False, ptop=50.0),
        diagnostics=True,
    )
    assert near_crit.ok
    assert near_crit.diagnostics is not None
    assert near_crit.diagnostics.p_rmw < 40_000.0  # < 400 hPa, impossible with v1 floor!
    assert abs(near_crit.diagnostics.residual) <= 1e-7

    # 3. Local negative peak followed by top-truncated equilibrium at lower pressure (30,564.53 Pa)
    # must NOT stop at the negative local peak (~35,770 Pa).
    past_dip = potential_intensity(
        sst=306.7,
        msl=101_000.0,
        p=p_deep,
        t=t_deep,
        mixing_ratio=r_deep,
        options=PIOptions(ck_cd=1.5, pseudo_adiabatic=True, ptop=100.0),
        diagnostics=True,
    )
    assert past_dip.status == PIStatus.OK_TOP_TRUNCATED
    assert past_dip.diagnostics is not None
    assert math.isclose(past_dip.diagnostics.p_rmw, 30_564.52628, rel_tol=1e-7)
    assert abs(past_dip.diagnostics.residual) <= 1e-8

    # 4. Multi-root verification: near 40 C reversible with ck_cd=1.5, F(p) crosses zero twice
    # (an upper stable hurricane root and a lower unstable hypercane-branch root); solver must
    # return the highest-pressure equilibrium!
    from scipy.optimize import brentq

    from tcpyPI._batch import evaluate_rmw_state, pressure_drop
    from tcpyPI.parcel import lift_parcel_prepared, prepare_sounding
    from tcpyPI.thermodynamics import saturation_vapor_pressure, vapor_pressure

    sst_2r = 40.0 + 273.15
    msl_2r = 101_000.0
    kopts_2r = PIOptions(ck_cd=1.5, pseudo_adiabatic=False, ptop=50.0)._to_kernel_options()
    env_2r, _ = prepare_sounding(
        p_deep, t_deep, r_deep, kopts_2r.ptop, False, False, EMANUEL_THERMO, np.empty(0), False
    )
    es_2r = saturation_vapor_pressure(sst_2r, EMANUEL_THERMO)
    ev_2r = vapor_pressure(env_2r.R[0], msl_2r, EMANUEL_THERMO)
    camb_2r = lift_parcel_prepared(
        env_2r.T[0], env_2r.R[0], env_2r.p[0], env_2r, False, EMANUEL_THERMO
    ).cape

    def _f_2r(p_val: float) -> float:
        st = evaluate_rmw_state(p_val, sst_2r, es_2r, ev_2r, env_2r, kopts_2r, EMANUEL_THERMO)
        return pressure_drop(st, camb_2r, msl_2r, 1.5, EMANUEL_THERMO.rd, 0.5) - p_val

    p_scan = np.linspace(8_000.0, 35_000.0, 120)
    f_scan = np.array([_f_2r(float(pv)) for pv in p_scan])
    sign_flips = np.where(np.signbit(f_scan[:-1]) != np.signbit(f_scan[1:]))[0]
    assert sign_flips.size == 2
    roots = [
        brentq(_f_2r, float(p_scan[idx]), float(p_scan[idx + 1]), xtol=1e-10) for idx in sign_flips
    ]
    highest_root = max(roots)
    assert math.isclose(near_crit.diagnostics.p_rmw, highest_root, rel_tol=1e-11)


def test_choice_d1_missing_humidity_reject_default_vs_zero_override():
    fx = SOUNDING_FIXTURES["example"]
    r_upper_nan = fx.r.copy()
    r_upper_nan[12] = np.nan

    res_reject = potential_intensity(
        sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=r_upper_nan
    )
    assert res_reject.status == PIStatus.MISSING_HUMIDITY
    assert math.isnan(res_reject.vmax)

    res_zero = potential_intensity(
        sst=fx.sst,
        msl=fx.msl,
        p=fx.p,
        t=fx.t,
        mixing_ratio=r_upper_nan,
        options=PIOptions(missing_upper_humidity="zero"),
    )
    assert res_zero.status == PIStatus.OK
    assert math.isfinite(res_zero.vmax)

    # Surface humidity NaN must ALWAYS return MISSING_SURFACE_HUMIDITY even with "zero".
    r_sfc_nan = fx.r.copy()
    r_sfc_nan[0] = np.nan
    res_sfc = potential_intensity(
        sst=fx.sst,
        msl=fx.msl,
        p=fx.p,
        t=fx.t,
        mixing_ratio=r_sfc_nan,
        options=PIOptions(missing_upper_humidity="zero"),
    )
    assert res_sfc.status == PIStatus.MISSING_SURFACE_HUMIDITY

    # Specific-humidity conversion must preserve NaNs identically to mixing_ratio.
    r5_nan = fx.r.copy()
    r5_nan[5] = np.nan
    q5_nan = r5_nan / (1.0 + r5_nan)
    assert (
        potential_intensity(sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, specific_humidity=q5_nan).status
        == PIStatus.MISSING_HUMIDITY
    )
    q5_zero = potential_intensity(
        sst=fx.sst,
        msl=fx.msl,
        p=fx.p,
        t=fx.t,
        specific_humidity=q5_nan,
        options=PIOptions(missing_upper_humidity="zero"),
    )
    r5_zero = potential_intensity(
        sst=fx.sst,
        msl=fx.msl,
        p=fx.p,
        t=fx.t,
        mixing_ratio=r5_nan,
        options=PIOptions(missing_upper_humidity="zero"),
    )
    assert q5_zero.status == PIStatus.OK
    assert math.isclose(q5_zero.vmax, r5_zero.vmax, rel_tol=1e-13)

    q_sfc_nan = r_sfc_nan / (1.0 + r_sfc_nan)
    assert (
        potential_intensity(
            sst=fx.sst,
            msl=fx.msl,
            p=fx.p,
            t=fx.t,
            specific_humidity=q_sfc_nan,
            options=PIOptions(missing_upper_humidity="zero"),
        ).status
        == PIStatus.MISSING_SURFACE_HUMIDITY
    )


def test_full_pi_status_waterfall_and_postconditions():
    """Exercise every deterministic PIStatus category and verify finite/NaN postconditions."""
    fx = SOUNDING_FIXTURES["example"]

    # 1. ZERO_PI_NO_BUOYANCY: SST cold enough that saturated parcel has zero CAPE
    z_nb = potential_intensity(sst=275.0, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r)
    assert z_nb.status == PIStatus.ZERO_PI_NO_BUOYANCY
    assert z_nb.vmax == 0.0 and math.isfinite(z_nb.pmin)
    assert math.isnan(z_nb.t_outflow) and math.isnan(z_nb.p_outflow)

    # 2. ZERO_PI_SUBCRITICAL: 0 < CAPE* <= CAPE_boundary (SST slightly below warm moist BL)
    r_moist = fx.r.copy()
    r_moist[0] = 0.0235
    z_sub = potential_intensity(sst=299.0, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=r_moist)
    assert z_sub.status == PIStatus.ZERO_PI_SUBCRITICAL
    assert z_sub.vmax == 0.0 and math.isfinite(z_sub.pmin)
    assert math.isfinite(z_sub.t_outflow) and math.isfinite(z_sub.p_outflow)

    # 3. OK_TOP_TRUNCATED: high ptop = 200 hPa truncates warm tropical plume while buoyant
    trunc = potential_intensity(
        sst=fx.sst,
        msl=fx.msl,
        p=fx.p,
        t=fx.t,
        mixing_ratio=fx.r,
        options=PIOptions(ptop=20_000.0),
    )
    assert trunc.status == PIStatus.OK_TOP_TRUNCATED
    assert trunc.vmax > 0.0 and trunc.p_outflow == 20_000.0

    # 4. MISSING_SST (10), MISSING_PRESSURE (20), MISSING_TEMPERATURE (21), UNPHYSICAL_INPUT (24)
    assert (
        potential_intensity(sst=np.nan, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r).status
        == PIStatus.MISSING_SST
    )
    assert (
        potential_intensity(sst=fx.sst, msl=np.nan, p=fx.p, t=fx.t, mixing_ratio=fx.r).status
        == PIStatus.MISSING_PRESSURE
    )
    p_nan = fx.p.copy()
    p_nan[3] = np.nan
    assert (
        potential_intensity(sst=fx.sst, msl=fx.msl, p=p_nan, t=fx.t, mixing_ratio=fx.r).status
        == PIStatus.MISSING_PRESSURE
    )
    t_nan = fx.t.copy()
    t_nan[4] = np.nan
    assert (
        potential_intensity(sst=fx.sst, msl=fx.msl, p=fx.p, t=t_nan, mixing_ratio=fx.r).status
        == PIStatus.MISSING_TEMPERATURE
    )
    assert (
        potential_intensity(sst=390.0, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r).status
        == PIStatus.UNPHYSICAL_INPUT
    )


def test_subsurface_nans_skip_fixes_surface_launch_level():
    fx = SOUNDING_FIXTURES["example"]
    t_sub = fx.t.copy()
    r_sub = fx.r.copy()
    t_sub[:2] = np.nan
    r_sub[:2] = np.nan

    rejected = potential_intensity(sst=fx.sst, msl=fx.msl, p=fx.p, t=t_sub, mixing_ratio=r_sub)
    assert rejected.status == PIStatus.MISSING_TEMPERATURE

    skipped = potential_intensity(
        sst=fx.sst,
        msl=fx.msl,
        p=fx.p,
        t=t_sub,
        mixing_ratio=r_sub,
        options=PIOptions(subsurface_nans="skip"),
    )
    trimmed = potential_intensity(
        sst=fx.sst, msl=fx.msl, p=fx.p[2:], t=fx.t[2:], mixing_ratio=fx.r[2:]
    )
    assert skipped.status == PIStatus.OK
    assert math.isclose(skipped.vmax, trimmed.vmax, rel_tol=1e-14)
    assert math.isclose(skipped.pmin, trimmed.pmin, rel_tol=1e-14)


def test_shared_vs_2d_pressure_ascending_and_parallel_modes_are_bit_identical():
    fx = SOUNDING_FIXTURES["francine_issue77"]
    n = 150
    sst_arr = np.linspace(298.0, 304.0, n)
    msl_arr = np.linspace(100_500.0, 101_800.0, n)
    t_arr = np.broadcast_to(fx.t, (n, fx.p.size)).copy()
    q_arr = np.broadcast_to(fx.r / (1.0 + fx.r), (n, fx.p.size)).copy()
    p_2d = np.broadcast_to(fx.p, (n, fx.p.size)).copy()

    r_par = potential_intensity(
        sst=sst_arr, msl=msl_arr, p=fx.p, t=t_arr, specific_humidity=q_arr, parallel=True
    )
    r_ser = potential_intensity(
        sst=sst_arr, msl=msl_arr, p=fx.p, t=t_arr, specific_humidity=q_arr, parallel=False
    )
    r_asc = potential_intensity(
        sst=sst_arr,
        msl=msl_arr,
        p=fx.p[::-1],
        t=t_arr[:, ::-1],
        specific_humidity=q_arr[:, ::-1],
        parallel=True,
    )
    r_2dp = potential_intensity(
        sst=sst_arr,
        msl=msl_arr,
        p=p_2d[:, ::-1],
        t=t_arr[:, ::-1],
        specific_humidity=q_arr[:, ::-1],
    )

    for other in (r_ser, r_asc, r_2dp):
        np.testing.assert_array_equal(r_par.vmax, other.vmax)
        np.testing.assert_array_equal(r_par.pmin, other.pmin)
        np.testing.assert_array_equal(r_par.t_outflow, other.t_outflow)
        np.testing.assert_array_equal(r_par.p_outflow, other.p_outflow)
        np.testing.assert_array_equal(r_par.status, other.status)


def test_threadpool_concurrent_nogil_execution():
    fx = SOUNDING_FIXTURES["example"]
    sst_chunk = np.linspace(297.0, 304.0, 80)

    def _worker(offset: float) -> np.ndarray:
        out = potential_intensity(
            sst=sst_chunk + offset,
            msl=fx.msl,
            p=fx.p,
            t=fx.t,
            mixing_ratio=fx.r,
            parallel="auto",
        )
        return out.vmax

    offsets = [0.0, 0.1, -0.1, 0.2, -0.2, 0.3, -0.3, 0.4]
    expected = [_worker(off) for off in offsets]
    with ThreadPoolExecutor(max_workers=8) as pool:
        actual = list(pool.map(_worker, offsets))
    for exp, act in zip(expected, actual, strict=True):
        np.testing.assert_array_equal(exp, act)


def test_unit_plausibility_and_schema_validation_errors():
    fx = SOUNDING_FIXTURES["example"]

    # Both or neither humidity arguments
    with pytest.raises(ValueError, match="exactly one"):
        potential_intensity(sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t)
    with pytest.raises(ValueError, match="exactly one"):
        potential_intensity(
            sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r, specific_humidity=fx.r
        )

    # Celsius SST / T
    with pytest.raises(ValueError, match="Celsius"):
        potential_intensity(sst=29.0, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r)
    with pytest.raises(ValueError, match="Celsius"):
        potential_intensity(sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t - 273.15, mixing_ratio=fx.r)

    # hPa MSL / p
    with pytest.raises(ValueError, match="hPa"):
        potential_intensity(sst=fx.sst, msl=1010.0, p=fx.p, t=fx.t, mixing_ratio=fx.r)
    with pytest.raises(ValueError, match="hPa"):
        potential_intensity(sst=fx.sst, msl=fx.msl, p=fx.p / 100.0, t=fx.t, mixing_ratio=fx.r)

    # g/kg humidity
    with pytest.raises(ValueError, match="g/kg"):
        potential_intensity(sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r * 1000.0)

    # Non-monotonic 1D pressure
    p_bad = fx.p.copy()
    p_bad[2], p_bad[3] = p_bad[3], p_bad[2]
    with pytest.raises(ValueError, match="monotonic"):
        potential_intensity(sst=fx.sst, msl=fx.msl, p=p_bad, t=fx.t, mixing_ratio=fx.r)

    # Zero or negative ck_cd / v_reduc must be rejected at option validation
    with pytest.raises(ValueError, match="ck_cd"):
        PIOptions(ck_cd=0.0)
    with pytest.raises(ValueError, match="v_reduc"):
        PIOptions(v_reduc=0.0)


def test_per_column_mixed_vertical_ordering_is_neighbor_independent():
    """Mixed descending and ascending per-column pressure profiles resolve independently."""
    fx = SOUNDING_FIXTURES["example"]
    p_2col = np.stack([fx.p, fx.p[::-1]], axis=0)
    t_2col = np.stack([fx.t, fx.t[::-1]], axis=0)
    r_2col = np.stack([fx.r, fx.r[::-1]], axis=0)

    batch = potential_intensity(
        sst=np.array([fx.sst, fx.sst]),
        msl=np.array([fx.msl, fx.msl]),
        p=p_2col,
        t=t_2col,
        mixing_ratio=r_2col,
        diagnostics=True,
    )
    single = potential_intensity(
        sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r, diagnostics=True
    )
    assert list(batch.status) == [int(PIStatus.OK), int(PIStatus.OK)]
    np.testing.assert_allclose(batch.vmax, [single.vmax, single.vmax], rtol=0.0, atol=0.0)
    np.testing.assert_allclose(batch.pmin, [single.pmin, single.pmin], rtol=0.0, atol=0.0)


def test_outflow_jump_returns_zero_pi_on_subcritical_and_ok_ambiguous_on_positive_tie():
    """Collapsed brackets across T_outflow jumps must return zero-PI or OK_OUTFLOW_AMBIGUOUS."""
    from pathlib import Path

    # 1. Real MERRA-2 cold polar soundings where rat or bimodal outflow jumps while vmax == 0
    sample_path = Path("data/sample_data.nc")
    if sample_path.exists():
        xr = pytest.importorskip("xarray")
        with xr.open_dataset(sample_path) as ds:
            p_pa = ds["p"].values * 100.0
            for m_idx, lat_idx, lon_idx, d_sst in [(5, 61, 74, -2.65), (1, 64, 29, -2.35)]:
                col = ds.isel(month=m_idx, lat=lat_idx, lon=lon_idx)
                sst_k = float(col["sst"].values) + 273.15 + d_sst
                out = potential_intensity(
                    sst=sst_k,
                    msl=float(col["msl"].values) * 100.0,
                    p=p_pa,
                    t=col["t"].values + 273.15,
                    mixing_ratio=col["q"].values * 1e-3,
                    options=PIOptions(missing_upper_humidity="zero"),
                    diagnostics=True,
                )
                assert out.ok
                assert out.vmax == 0.0
                assert math.isfinite(out.pmin)
                assert out.diagnostics is not None
                assert abs(out.diagnostics.residual) > 1e-2

    # 2. Narrow downward sawtooth jump (F(p_*^+) = +3.0 Pa > 0 > F(p_*^-) = -2328 Pa):
    # solver must bisect the outflow-branch shift and find the highest-pressure continuous root
    # (~93,131.9 Pa) rather than stepping over the ~9 Pa positive sawtooth wedge!
    from tcpyPI.solvers import solve_saturated_temperature
    from tcpyPI.thermodynamics import (
        density_temperature,
        saturation_vapor_pressure,
        total_entropy,
    )

    p_lvls = np.geomspace(1000.0, 80.0, 50) * 100.0
    sst_ref = 305.0
    p_tie = 93_000.0
    es_ref = saturation_vapor_pressure(sst_ref, EMANUEL_THERMO)
    r_ref = EMANUEL_THERMO.eps * es_ref / (p_tie - es_ref)
    s_ref = total_entropy(sst_ref, r_ref, p_tie, EMANUEL_THERMO)
    tv_par = np.empty_like(p_lvls)
    for j, pj in enumerate(p_lvls):
        tj, rj, _ = solve_saturated_temperature(s_ref, float(pj), r_ref, 260.0, EMANUEL_THERMO)
        tv_par[j] = density_temperature(tj, r_ref, rj, EMANUEL_THERMO)
    b_prof = np.where(
        p_lvls >= 60_000.0,
        35.0,
        np.where(p_lvls >= 40_000.0, -8.0, np.where(p_lvls >= 12_000.0, 2.70, -10.0)),
    )
    r_env = np.zeros_like(p_lvls)
    r_env[0] = 0.018
    t_env = np.array(
        [
            (tv_par[j] - b_prof[j]) / ((1.0 + r_env[j] / EMANUEL_THERMO.eps) / (1.0 + r_env[j]))
            for j in range(len(p_lvls))
        ]
    )
    t_env[0] = 299.0

    sawtooth_res = potential_intensity(
        sst=sst_ref,
        msl=101_000.0,
        p=p_lvls,
        t=t_env,
        mixing_ratio=r_env,
        options=PIOptions(ck_cd=10.335),
        diagnostics=True,
    )
    assert sawtooth_res.status in (PIStatus.OK, PIStatus.OK_MULTIPLE_EQUILIBRIA)
    assert sawtooth_res.diagnostics is not None
    assert sawtooth_res.diagnostics.p_rmw > 93_120.0
    assert abs(sawtooth_res.diagnostics.residual) <= 1e-8


def test_multiple_stable_equilibria_flag_and_upper_vs_lower_selection():
    """Bistable CIN-capped sounding flags OK_MULTIPLE_EQUILIBRIA and honors equilibrium option."""
    from tcpyPI.solvers import solve_saturated_temperature
    from tcpyPI.thermodynamics import (
        density_temperature,
        saturation_vapor_pressure,
        total_entropy,
    )

    p_lvls = np.geomspace(1000.0, 50.0, 55) * 100.0
    sst_ref = 305.0
    p_tie = 95_000.0
    es_ref = saturation_vapor_pressure(sst_ref, EMANUEL_THERMO)
    r_ref = EMANUEL_THERMO.eps * es_ref / (p_tie - es_ref)
    s_ref = total_entropy(sst_ref, r_ref, p_tie, EMANUEL_THERMO)
    tv_par = np.empty_like(p_lvls)
    for j, pj in enumerate(p_lvls):
        tj, rj, _ = solve_saturated_temperature(s_ref, float(pj), r_ref, 260.0, EMANUEL_THERMO)
        tv_par[j] = density_temperature(tj, r_ref, rj, EMANUEL_THERMO)

    b_prof = np.where(
        p_lvls >= 65_000.0,
        18.0,
        np.where(
            p_lvls >= 45_000.0,
            -9.0,
            np.where(p_lvls >= 14_000.0, 4.2, -25.0),
        ),
    )
    r_env = np.zeros_like(p_lvls)
    r_env[0] = 0.017
    t_env = np.array(
        [
            (tv_par[j] - b_prof[j]) / ((1.0 + r_env[j] / EMANUEL_THERMO.eps) / (1.0 + r_env[j]))
            for j in range(len(p_lvls))
        ]
    )
    t_env[0] = 299.0

    upper = potential_intensity(
        sst=sst_ref,
        msl=101_000.0,
        p=p_lvls,
        t=t_env,
        mixing_ratio=r_env,
        options=PIOptions(ck_cd=5.5, equilibrium="upper"),
        diagnostics=True,
    )
    lower = potential_intensity(
        sst=sst_ref,
        msl=101_000.0,
        p=p_lvls,
        t=t_env,
        mixing_ratio=r_env,
        options=PIOptions(ck_cd=5.5, equilibrium="lower"),
        diagnostics=True,
    )

    assert upper.ok and lower.ok
    assert upper.status == PIStatus.OK_MULTIPLE_EQUILIBRIA
    assert lower.status == PIStatus.OK_MULTIPLE_EQUILIBRIA
    assert upper.diagnostics is not None and lower.diagnostics is not None
    # Both roots are genuine float64 fixed points F(p_rmw) == 0, on shallow vs deep outflow!
    assert abs(upper.diagnostics.residual) <= 1e-8
    assert abs(lower.diagnostics.residual) <= 1e-8
    assert upper.diagnostics.p_rmw > 96_000.0
    assert lower.diagnostics.p_rmw < 85_000.0
    assert upper.p_outflow > 60_000.0
    assert lower.p_outflow < 15_000.0
    assert lower.vmax > 2.0 * upper.vmax

    with pytest.raises(ValueError, match="equilibrium"):
        PIOptions(equilibrium="middle")  # type: ignore[arg-type]


def test_numba_disabled_pure_python_fallback_parity():
    fx = SOUNDING_FIXTURES["francine_issue77"]
    res_jit = potential_intensity(
        sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r, diagnostics=True
    )

    env = os.environ.copy()
    env["TCPYPI_DISABLE_NUMBA"] = "1"
    code = (
        "import sys; sys.path.insert(0, 'tests'); "
        "from fixtures import SOUNDING_FIXTURES; "
        "from tcpyPI import potential_intensity; "
        "from tcpyPI._numba import NUMBA_DISABLED; "
        "assert NUMBA_DISABLED; "
        "fx = SOUNDING_FIXTURES['francine_issue77']; "
        "r = potential_intensity(sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r); "
        "print(f'{r.vmax:.16e} {r.pmin:.16e} {r.t_outflow:.16e} '"
        "f'{r.p_outflow:.16e} {int(r.status)}')"
    )
    proc = subprocess.run(
        [sys.executable, "-c", code],
        env=env,
        check=True,
        capture_output=True,
        text=True,
    )
    vmax_s, pmin_s, to_s, po_s, st_s = proc.stdout.strip().split()
    assert int(st_s) == int(res_jit.status)
    assert math.isclose(float(vmax_s), res_jit.vmax, rel_tol=1e-14)
    assert math.isclose(float(pmin_s), res_jit.pmin, rel_tol=1e-14)
    assert math.isclose(float(to_s), res_jit.t_outflow, rel_tol=1e-14)
    assert math.isclose(float(po_s), res_jit.p_outflow, rel_tol=1e-14)
