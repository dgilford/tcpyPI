"""Comprehensive parity-free tests for :func:`tcpyPI.potential_intensity` and status codes."""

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
    PotentialIntensityOptions,
    PotentialIntensityStatus,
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
    opts = PotentialIntensityOptions(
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
    assert np.all(res.status == int(PotentialIntensityStatus.OK))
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
    assert np.all(res_default.status == int(PotentialIntensityStatus.OK))
    assert np.all(res_default.vmax > 0.0)
    # Continuous across 278.15 K (no 34 m/s -> NaN cliff!)
    assert abs(res_default.vmax[1] - res_default.vmax[3]) < 1.0

    res_masked = potential_intensity(
        sst=sst_sweep,
        msl=fx.msl,
        p=fx.p,
        t=t_cold_air,
        mixing_ratio=r_cold_air,
        options=PotentialIntensityOptions(sst_min=278.15),
    )
    assert list(res_masked.status) == [
        int(PotentialIntensityStatus.OK),
        int(PotentialIntensityStatus.OK),
        int(PotentialIntensityStatus.COLD_SST),
        int(PotentialIntensityStatus.COLD_SST),
        int(PotentialIntensityStatus.COLD_SST),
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
        options=PotentialIntensityOptions(pseudo_adiabatic=True, p_top=50.0),
    )
    assert hyper.status == PotentialIntensityStatus.HYPERCANE_NO_EQUILIBRIUM
    assert math.isnan(hyper.vmax) and math.isnan(hyper.pmin)

    # 2. Near-critical reversible storm (40 C SST, ck_cd=1.5): narrow +2.9 hPa hump around 233 hPa
    # (well below v1's 400 hPa bailout!) must converge cleanly under C1!
    near_crit = potential_intensity(
        sst=40.0 + 273.15,
        msl=101_000.0,
        p=p_deep,
        t=t_deep,
        mixing_ratio=r_deep,
        options=PotentialIntensityOptions(ck_cd=1.5, pseudo_adiabatic=False, p_top=50.0),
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
        options=PotentialIntensityOptions(ck_cd=1.5, pseudo_adiabatic=True, p_top=100.0),
        diagnostics=True,
    )
    assert past_dip.status == PotentialIntensityStatus.OK_TOP_TRUNCATED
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
    kopts_2r = PotentialIntensityOptions(
        ck_cd=1.5, pseudo_adiabatic=False, p_top=50.0
    )._to_kernel_options()
    env_2r, _ = prepare_sounding(
        p_deep, t_deep, r_deep, kopts_2r.p_top, False, False, EMANUEL_THERMO, np.empty(0), False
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

    # 5. Near-critical deep C1 multi-root cases (Fable R3 #1 / R4 #3 & Astra-R2 #1):
    # narrow positive hump between two negative march samples must NOT skip the upper root,
    # both roots must match the independent brentq oracle, and lower top-truncated root must
    # report OK_TOP_TRUNCATED (3 > 5) with diagnostics.multiple_equilibria == True!
    from fixtures import SoundingFixture

    fx_deep_310 = SoundingFixture("deep_310", 310.0, 101_000.0, p_deep, t_deep, r_deep)
    u_310 = potential_intensity(
        sst=310.0,
        msl=101_000.0,
        p=p_deep,
        t=t_deep,
        mixing_ratio=r_deep,
        options=PotentialIntensityOptions(
            ck_cd=1.033, pseudo_adiabatic=True, p_top=50.0, equilibrium="upper"
        ),
        diagnostics=True,
    )
    l_310 = potential_intensity(
        sst=310.0,
        msl=101_000.0,
        p=p_deep,
        t=t_deep,
        mixing_ratio=r_deep,
        options=PotentialIntensityOptions(
            ck_cd=1.033, pseudo_adiabatic=True, p_top=50.0, equilibrium="lower"
        ),
        diagnostics=True,
    )
    vu_ref, pu_ref, _, lnb_u_ref, prmw_u_ref = oracle_potential_intensity(
        fx_deep_310,
        ck_cd=1.033,
        pseudo_adiabatic=True,
        p_top=50.0,
        bracket=(34_650.0, 34_850.0),
    )
    vl_ref, pl_ref, _, lnb_l_ref, prmw_l_ref = oracle_potential_intensity(
        fx_deep_310,
        ck_cd=1.033,
        pseudo_adiabatic=True,
        p_top=50.0,
        bracket=(31_350.0, 31_550.0),
    )
    assert u_310.status == PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA
    assert l_310.status == PotentialIntensityStatus.OK_TOP_TRUNCATED
    assert u_310.diagnostics is not None and l_310.diagnostics is not None
    assert u_310.diagnostics.multiple_equilibria is True
    assert l_310.diagnostics.multiple_equilibria is True
    assert abs(u_310.diagnostics.residual) <= 1e-8
    assert abs(l_310.diagnostics.residual) <= 1e-8
    assert math.isclose(u_310.diagnostics.p_rmw, prmw_u_ref, rel_tol=1e-10)
    assert math.isclose(u_310.vmax, vu_ref, rel_tol=1e-10)
    assert math.isclose(u_310.pmin, pu_ref, rel_tol=1e-10)
    assert math.isclose(u_310.p_outflow, lnb_u_ref, rel_tol=1e-10)
    assert math.isclose(l_310.diagnostics.p_rmw, prmw_l_ref, rel_tol=1e-10)
    assert math.isclose(l_310.vmax, vl_ref, rel_tol=1e-10)
    assert math.isclose(l_310.pmin, pl_ref, rel_tol=1e-10)
    assert l_310.p_outflow == lnb_l_ref == 50.0

    # Second narrow-hump parameter set (sst=310.25, ck_cd=1.008)
    u_310b = potential_intensity(
        sst=310.25,
        msl=101_000.0,
        p=p_deep,
        t=t_deep,
        mixing_ratio=r_deep,
        options=PotentialIntensityOptions(
            ck_cd=1.008, pseudo_adiabatic=True, p_top=50.0, equilibrium="upper"
        ),
        diagnostics=True,
    )
    l_310b = potential_intensity(
        sst=310.25,
        msl=101_000.0,
        p=p_deep,
        t=t_deep,
        mixing_ratio=r_deep,
        options=PotentialIntensityOptions(
            ck_cd=1.008, pseudo_adiabatic=True, p_top=50.0, equilibrium="lower"
        ),
        diagnostics=True,
    )
    assert u_310b.status == PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA
    assert l_310b.status == PotentialIntensityStatus.OK_TOP_TRUNCATED
    assert u_310b.diagnostics is not None and l_310b.diagnostics is not None
    assert u_310b.diagnostics.multiple_equilibria is True
    assert l_310b.diagnostics.multiple_equilibria is True
    assert math.isclose(u_310b.diagnostics.p_rmw, 34_829.928, abs_tol=1e-2)
    assert math.isclose(l_310b.diagnostics.p_rmw, 32_181.819, abs_tol=1e-2)
    assert abs(u_310b.diagnostics.residual) <= 1e-8
    assert abs(l_310b.diagnostics.residual) <= 1e-8

    # 4. Same-outflow swallowtail / boundary-LCL kink lower equilibria (sst=303.0,
    #    pseudo_adiabatic=True, p_top=50.0) at ck_cd=3.2665 (Astra R7 #2) and ck_cd=3.2669
    #    (Astra R8 #1, narrow ~97 Pa arch below the 100 hPa boundary-LCL kink at 10,440.52 Pa)!
    from fixtures import SoundingFixture

    fx_c1_303 = SoundingFixture("c1_303", 303.0, 101_000.0, p_deep, t_deep, r_deep)
    for ck_303, brk_u_303, brk_l_303 in (
        (3.2665, (11_000.0, 11_500.0), (10_429.0, 10_430.0)),
        (3.2669, (11_000.0, 11_500.0), (10_300.0, 10_375.0)),
    ):
        u_303 = potential_intensity(
            sst=303.0,
            msl=101_000.0,
            p=p_deep,
            t=t_deep,
            mixing_ratio=r_deep,
            options=PotentialIntensityOptions(
                ck_cd=ck_303, pseudo_adiabatic=True, p_top=50.0, equilibrium="upper"
            ),
            diagnostics=True,
        )
        l_303 = potential_intensity(
            sst=303.0,
            msl=101_000.0,
            p=p_deep,
            t=t_deep,
            mixing_ratio=r_deep,
            options=PotentialIntensityOptions(
                ck_cd=ck_303, pseudo_adiabatic=True, p_top=50.0, equilibrium="lower"
            ),
            diagnostics=True,
        )
        vu_303, pu_303, _, _, prmw_u303 = oracle_potential_intensity(
            fx_c1_303, ck_cd=ck_303, pseudo_adiabatic=True, p_top=50.0, bracket=brk_u_303
        )
        vl_303, pl_303, _, _, prmw_l303 = oracle_potential_intensity(
            fx_c1_303, ck_cd=ck_303, pseudo_adiabatic=True, p_top=50.0, bracket=brk_l_303
        )
        assert u_303.status == PotentialIntensityStatus.OK_TOP_TRUNCATED
        assert l_303.status == PotentialIntensityStatus.OK_TOP_TRUNCATED
        assert u_303.diagnostics is not None and l_303.diagnostics is not None
        assert u_303.diagnostics.multiple_equilibria is True
        assert l_303.diagnostics.multiple_equilibria is True
        assert abs(u_303.diagnostics.residual) <= 1e-8
        assert abs(l_303.diagnostics.residual) <= 1e-8
        assert math.isclose(u_303.diagnostics.p_rmw, prmw_u303, rel_tol=1e-10)
        assert math.isclose(l_303.diagnostics.p_rmw, prmw_l303, rel_tol=1e-10)
        assert math.isclose(u_303.vmax, vu_303, rel_tol=1e-10)
        assert math.isclose(l_303.vmax, vl_303, rel_tol=1e-10)
        assert math.isclose(u_303.pmin, pu_303, rel_tol=1e-10)
        assert math.isclose(l_303.pmin, pl_303, rel_tol=1e-10)

    # 5. Isothermal-stratosphere (195 K) bistable pairs across >0.70 log-pressure outflow shift
    #    (Fable R10 #1: (ck_cd=1.084, sst=309.5) and (ck_cd=1.26, sst=308.0))!
    for ck_iso, sst_iso, brk_u_iso, brk_l_iso in (
        (1.084, 309.5, (36_800.0, 37_050.0), (30_400.0, 30_650.0)),
        (1.260, 308.0, (41_300.0, 41_500.0), (28_150.0, 28_350.0)),
    ):
        fx_iso = SoundingFixture("c1_iso", sst_iso, 101_000.0, p_deep, t_deep, r_deep)
        u_iso = potential_intensity(
            sst=sst_iso,
            msl=101_000.0,
            p=p_deep,
            t=t_deep,
            mixing_ratio=r_deep,
            options=PotentialIntensityOptions(
                ck_cd=ck_iso, pseudo_adiabatic=True, p_top=50.0, equilibrium="upper"
            ),
            diagnostics=True,
        )
        l_iso = potential_intensity(
            sst=sst_iso,
            msl=101_000.0,
            p=p_deep,
            t=t_deep,
            mixing_ratio=r_deep,
            options=PotentialIntensityOptions(
                ck_cd=ck_iso, pseudo_adiabatic=True, p_top=50.0, equilibrium="lower"
            ),
            diagnostics=True,
        )
        vu_i, pu_i, _, _, prmw_ui = oracle_potential_intensity(
            fx_iso, ck_cd=ck_iso, pseudo_adiabatic=True, p_top=50.0, bracket=brk_u_iso
        )
        vl_i, pl_i, _, _, prmw_li = oracle_potential_intensity(
            fx_iso, ck_cd=ck_iso, pseudo_adiabatic=True, p_top=50.0, bracket=brk_l_iso
        )
        assert u_iso.status == PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA
        assert l_iso.status == PotentialIntensityStatus.OK_TOP_TRUNCATED
        assert u_iso.diagnostics is not None and l_iso.diagnostics is not None
        assert u_iso.diagnostics.multiple_equilibria is True
        assert l_iso.diagnostics.multiple_equilibria is True
        assert abs(u_iso.diagnostics.residual) <= 1e-8
        assert abs(l_iso.diagnostics.residual) <= 1e-8
        assert math.isclose(u_iso.diagnostics.p_rmw, prmw_ui, rel_tol=1e-10)
        assert math.isclose(l_iso.diagnostics.p_rmw, prmw_li, rel_tol=1e-10)
        assert math.isclose(u_iso.vmax, vu_i, rel_tol=1e-10)
        assert math.isclose(l_iso.vmax, vl_i, rel_tol=1e-10)
        assert math.isclose(u_iso.pmin, pu_i, rel_tol=1e-10)
        assert math.isclose(l_iso.pmin, pl_i, rel_tol=1e-10)

    # Guard deep-sounding evaluation budget on isothermal stratosphere march (Fable R9):
    deep_budget = potential_intensity(
        sst=309.0,
        msl=101_000.0,
        p=p_deep,
        t=t_deep,
        mixing_ratio=r_deep,
        options=PotentialIntensityOptions(ck_cd=1.04, pseudo_adiabatic=True, p_top=50.0),
        diagnostics=True,
    )
    assert deep_budget.diagnostics is not None
    assert int(deep_budget.diagnostics.evaluations) <= 120


def test_choice_d1_missing_humidity_reject_default_vs_zero_override():
    fx = SOUNDING_FIXTURES["example"]
    r_upper_nan = fx.r.copy()
    r_upper_nan[12] = np.nan

    res_reject = potential_intensity(
        sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=r_upper_nan
    )
    assert res_reject.status == PotentialIntensityStatus.MISSING_HUMIDITY
    assert math.isnan(res_reject.vmax)

    res_zero = potential_intensity(
        sst=fx.sst,
        msl=fx.msl,
        p=fx.p,
        t=fx.t,
        mixing_ratio=r_upper_nan,
        options=PotentialIntensityOptions(missing_upper_humidity="zero"),
    )
    assert res_zero.status == PotentialIntensityStatus.OK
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
        options=PotentialIntensityOptions(missing_upper_humidity="zero"),
    )
    assert res_sfc.status == PotentialIntensityStatus.MISSING_SURFACE_HUMIDITY

    # Specific-humidity conversion must preserve NaNs identically to mixing_ratio.
    r5_nan = fx.r.copy()
    r5_nan[5] = np.nan
    q5_nan = r5_nan / (1.0 + r5_nan)
    assert (
        potential_intensity(sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, specific_humidity=q5_nan).status
        == PotentialIntensityStatus.MISSING_HUMIDITY
    )
    q5_zero = potential_intensity(
        sst=fx.sst,
        msl=fx.msl,
        p=fx.p,
        t=fx.t,
        specific_humidity=q5_nan,
        options=PotentialIntensityOptions(missing_upper_humidity="zero"),
    )
    r5_zero = potential_intensity(
        sst=fx.sst,
        msl=fx.msl,
        p=fx.p,
        t=fx.t,
        mixing_ratio=r5_nan,
        options=PotentialIntensityOptions(missing_upper_humidity="zero"),
    )
    assert q5_zero.status == PotentialIntensityStatus.OK
    assert math.isclose(q5_zero.vmax, r5_zero.vmax, rel_tol=1e-13)

    q_sfc_nan = r_sfc_nan / (1.0 + r_sfc_nan)
    assert (
        potential_intensity(
            sst=fx.sst,
            msl=fx.msl,
            p=fx.p,
            t=fx.t,
            specific_humidity=q_sfc_nan,
            options=PotentialIntensityOptions(missing_upper_humidity="zero"),
        ).status
        == PotentialIntensityStatus.MISSING_SURFACE_HUMIDITY
    )


def test_full_pi_status_waterfall_and_postconditions():
    """Exercise every PotentialIntensityStatus category and verify finite/NaN postconditions."""
    fx = SOUNDING_FIXTURES["example"]

    # 1. ZERO_NO_BUOYANCY: SST cold enough that saturated parcel has zero CAPE
    z_nb = potential_intensity(sst=275.0, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r)
    assert z_nb.status == PotentialIntensityStatus.ZERO_NO_BUOYANCY
    assert z_nb.vmax == 0.0 and math.isfinite(z_nb.pmin)
    assert math.isnan(z_nb.t_outflow) and math.isnan(z_nb.p_outflow)

    # 2. ZERO_SUBCRITICAL: 0 < CAPE* <= CAPE_boundary (SST slightly below warm moist BL)
    r_moist = fx.r.copy()
    r_moist[0] = 0.0235
    z_sub = potential_intensity(sst=299.0, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=r_moist)
    assert z_sub.status == PotentialIntensityStatus.ZERO_SUBCRITICAL
    assert z_sub.vmax == 0.0 and math.isfinite(z_sub.pmin)
    assert math.isfinite(z_sub.t_outflow) and math.isfinite(z_sub.p_outflow)

    # 3. OK_TOP_TRUNCATED: high ptop = 200 hPa truncates warm tropical plume while buoyant
    trunc = potential_intensity(
        sst=fx.sst,
        msl=fx.msl,
        p=fx.p,
        t=fx.t,
        mixing_ratio=fx.r,
        options=PotentialIntensityOptions(p_top=20_000.0),
    )
    assert trunc.status == PotentialIntensityStatus.OK_TOP_TRUNCATED
    assert trunc.vmax > 0.0 and trunc.p_outflow == 20_000.0

    # 4. MISSING_SST (10), MISSING_PRESSURE (20), MISSING_TEMPERATURE (21), UNPHYSICAL_INPUT (24)
    assert (
        potential_intensity(sst=np.nan, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r).status
        == PotentialIntensityStatus.MISSING_SST
    )
    assert (
        potential_intensity(sst=fx.sst, msl=np.nan, p=fx.p, t=fx.t, mixing_ratio=fx.r).status
        == PotentialIntensityStatus.MISSING_PRESSURE
    )
    p_nan = fx.p.copy()
    p_nan[3] = np.nan
    assert (
        potential_intensity(sst=fx.sst, msl=fx.msl, p=p_nan, t=fx.t, mixing_ratio=fx.r).status
        == PotentialIntensityStatus.MISSING_PRESSURE
    )
    t_nan = fx.t.copy()
    t_nan[4] = np.nan
    assert (
        potential_intensity(sst=fx.sst, msl=fx.msl, p=fx.p, t=t_nan, mixing_ratio=fx.r).status
        == PotentialIntensityStatus.MISSING_TEMPERATURE
    )
    assert (
        potential_intensity(sst=390.0, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r).status
        == PotentialIntensityStatus.UNPHYSICAL_INPUT
    )


def test_subsurface_nans_skip_fixes_surface_launch_level():
    fx = SOUNDING_FIXTURES["example"]
    t_sub = fx.t.copy()
    r_sub = fx.r.copy()
    t_sub[:2] = np.nan
    r_sub[:2] = np.nan

    rejected = potential_intensity(sst=fx.sst, msl=fx.msl, p=fx.p, t=t_sub, mixing_ratio=r_sub)
    assert rejected.status == PotentialIntensityStatus.MISSING_TEMPERATURE

    skipped = potential_intensity(
        sst=fx.sst,
        msl=fx.msl,
        p=fx.p,
        t=t_sub,
        mixing_ratio=r_sub,
        options=PotentialIntensityOptions(subsurface_nans="skip"),
    )
    trimmed = potential_intensity(
        sst=fx.sst, msl=fx.msl, p=fx.p[2:], t=fx.t[2:], mixing_ratio=fx.r[2:]
    )
    assert skipped.status == PotentialIntensityStatus.OK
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

    # Zero or negative ck_cd / wind_reduction must be rejected at option validation
    with pytest.raises(ValueError, match="ck_cd"):
        PotentialIntensityOptions(ck_cd=0.0)
    with pytest.raises(ValueError, match="wind_reduction"):
        PotentialIntensityOptions(wind_reduction=0.0)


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
    assert list(batch.status) == [
        int(PotentialIntensityStatus.OK),
        int(PotentialIntensityStatus.OK),
    ]
    np.testing.assert_allclose(batch.vmax, [single.vmax, single.vmax], rtol=0.0, atol=0.0)
    np.testing.assert_allclose(batch.pmin, [single.pmin, single.pmin], rtol=0.0, atol=0.0)


def test_merra2_polar_zero_pi_outflow_jumps():
    """Real MERRA-2 cold polar soundings where rat jumps while vmax == 0 return zero-PI."""
    from pathlib import Path

    sample_path = Path(__file__).resolve().parent.parent / "data" / "sample_data.nc"
    if not sample_path.exists():
        pytest.skip("data/sample_data.nc not present.")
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
                options=PotentialIntensityOptions(missing_upper_humidity="zero"),
                diagnostics=True,
            )
            assert out.ok
            assert out.vmax == 0.0
            assert math.isfinite(out.pmin)
            assert out.diagnostics is not None
            assert abs(out.diagnostics.residual) > 1e-2


def test_outflow_jump_sawtooth_and_ok_outflow_ambiguous():
    """Pure-NumPy tests for downward sawtooth root discovery and OK_OUTFLOW_AMBIGUOUS."""
    # 1. Narrow downward sawtooth jump (F(p_*^+) = +3.0 Pa > 0 > F(p_*^-) = -2328 Pa):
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
        options=PotentialIntensityOptions(ck_cd=10.335),
        diagnostics=True,
    )
    assert sawtooth_res.status in (
        PotentialIntensityStatus.OK,
        PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA,
    )
    assert sawtooth_res.diagnostics is not None
    assert sawtooth_res.diagnostics.p_rmw > 93_120.0
    assert abs(sawtooth_res.diagnostics.residual) <= 1e-8

    # 3. Direct compact synthetic OK_OUTFLOW_AMBIGUOUS case (Astra-R2 #3 & Fable R3 #2)
    p_amb = 96_000.0 * np.exp(-0.0075 * np.arange(-1, 8))
    t_amb = np.array(
        [
            295.0,
            302.77389849,
            296.47919845,
            300.35655633,
            305.78463337,
            301.48077333,
            297.17705384,
            300.83506704,
            305.48841361,
        ]
    )
    r_amb = np.full(9, 0.008)
    r_amb[3] = 0.018
    out_amb = potential_intensity(
        sst=300.0,
        msl=96_020.0,
        p=p_amb,
        t=t_amb,
        mixing_ratio=r_amb,
        options=PotentialIntensityOptions(ck_cd=2.7860535),
        diagnostics=True,
    )
    assert out_amb.status == PotentialIntensityStatus.OK_OUTFLOW_AMBIGUOUS
    assert out_amb.diagnostics is not None
    assert math.isclose(out_amb.diagnostics.p_rmw, 96_000.0, abs_tol=1e-3)
    assert math.isclose(out_amb.vmax, 4.79246, rel_tol=1e-4)
    assert math.isclose(out_amb.diagnostics.residual, 0.01591, abs_tol=5e-4)


def test_outflow_jump_and_status_classification_unit_helpers():
    """Directly unit-test all branches of _has_outflow_jump and _classify_equilibrium_status."""
    from tcpyPI._batch import RmwState, _classify_equilibrium_status, _has_outflow_jump
    from tcpyPI.status import (
        PARCEL_NO_BUOYANCY,
        PARCEL_OK,
        PARCEL_TOP_TRUNCATED,
        STATUS_OK,
        STATUS_OK_MULTIPLE_EQUILIBRIA,
        STATUS_OK_OUTFLOW_AMBIGUOUS,
        STATUS_OK_TOP_TRUNCATED,
        STATUS_ZERO_NO_BUOYANCY,
        STATUS_ZERO_SUBCRITICAL,
    )

    def _mk_state(
        cape_s: float = 1200.0,
        cape_b: float = 400.0,
        p_out: float = 20_000.0,
        out_st: int = PARCEL_OK,
        p_lfc: float = 95_000.0,
        p_next: float = math.nan,
    ) -> RmwState:
        return RmwState(
            ok=True,
            failure_status=0,
            cape_boundary=cape_b,
            cape_saturated=cape_s,
            t_outflow=205.0,
            p_outflow=p_out,
            outflow_status=out_st,
            j_outflow_m=10,
            outflow_status_m=out_st,
            rat=1.45,
            tv_surface=302.0,
            p_lfc=p_lfc,
            p_next_plume=p_next,
            j_outflow=10,
        )

    # Branch 1: dissipative_heating=False -> False
    assert not _has_outflow_jump(_mk_state(p_out=60_000.0), _mk_state(p_out=20_000.0), False)
    # Branch 2: buoyancy-onset sentinel jump (p_out=NaN vs finite): True iff cape_boundary > 0
    assert not _has_outflow_jump(
        _mk_state(), _mk_state(cape_s=0.0, cape_b=0.0, p_out=math.nan), True
    )
    assert _has_outflow_jump(_mk_state(), _mk_state(cape_s=0.0, cape_b=250.0, p_out=math.nan), True)
    # Branch 3: both p_out=NaN -> False
    assert not _has_outflow_jump(
        _mk_state(cape_s=0.0, p_out=math.nan), _mk_state(cape_s=0.0, p_out=math.nan), True
    )
    # Branch 4: s_lo.p_lfc < s_hi.p_outflow -> True
    assert _has_outflow_jump(
        _mk_state(p_lfc=55_000.0, p_out=18_000.0),
        _mk_state(p_lfc=95_000.0, p_out=60_000.0),
        True,
    )
    # Branch 5: p_next_plume separating LFCs -> True
    assert _has_outflow_jump(
        _mk_state(p_out=18_000.0, p_lfc=95_000.0),
        _mk_state(p_out=50_000.0, p_lfc=95_000.0, p_next=40_000.0),
        True,
    )
    # Branch 6: _LARGE_JUMP_LOG_P (> 0.5 in log p) fallback -> True
    assert _has_outflow_jump(_mk_state(p_out=20_000.0), _mk_state(p_out=60_000.0), True)
    # Smooth nearby same-plume states -> False
    assert not _has_outflow_jump(_mk_state(p_out=19_500.0), _mk_state(p_out=20_000.0), True)

    # _classify_equilibrium_status: zero-PI statuses (1, 2) are NEVER overwritten by has_multiple!
    s_no_buoy = _mk_state(cape_s=0.0, cape_b=0.0, p_out=math.nan, out_st=PARCEL_NO_BUOYANCY)
    assert _classify_equilibrium_status(s_no_buoy, s_no_buoy, 0.0, False, True) == (
        STATUS_ZERO_NO_BUOYANCY
    )
    s_subcrit = _mk_state(cape_s=300.0, cape_b=500.0, p_out=25_000.0, out_st=PARCEL_OK)
    assert _classify_equilibrium_status(s_subcrit, s_subcrit, 0.0, False, True) == (
        STATUS_ZERO_SUBCRITICAL
    )

    # Positive-PI precedence: 4 (AMBIGUOUS) > 3 (TOP_TRUNCATED) > 5 (MULTIPLE) > 0 (OK)
    s_pos = _mk_state()
    s_top = _mk_state(out_st=PARCEL_TOP_TRUNCATED, p_out=5000.0)
    assert _classify_equilibrium_status(s_pos, s_pos, 50.0, False, False) == STATUS_OK
    assert _classify_equilibrium_status(s_pos, s_pos, 50.0, False, True) == (
        STATUS_OK_MULTIPLE_EQUILIBRIA
    )
    assert _classify_equilibrium_status(s_top, s_top, 50.0, False, True) == STATUS_OK_TOP_TRUNCATED
    assert (
        _classify_equilibrium_status(s_top, s_pos, 50.0, True, True) == STATUS_OK_OUTFLOW_AMBIGUOUS
    )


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
        options=PotentialIntensityOptions(ck_cd=5.5, equilibrium="upper"),
        diagnostics=True,
    )
    lower = potential_intensity(
        sst=sst_ref,
        msl=101_000.0,
        p=p_lvls,
        t=t_env,
        mixing_ratio=r_env,
        options=PotentialIntensityOptions(ck_cd=5.5, equilibrium="lower"),
        diagnostics=True,
    )

    assert upper.ok and lower.ok
    assert upper.status == PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA
    assert lower.status == PotentialIntensityStatus.OK_TOP_TRUNCATED
    assert upper.diagnostics is not None and lower.diagnostics is not None
    assert upper.diagnostics.multiple_equilibria is True
    assert lower.diagnostics.multiple_equilibria is True
    # Both roots are genuine float64 fixed points F(p_rmw) == 0, on shallow vs deep outflow!
    assert abs(upper.diagnostics.residual) <= 1e-8
    assert abs(lower.diagnostics.residual) <= 1e-8
    assert upper.diagnostics.p_rmw > 96_000.0
    assert lower.diagnostics.p_rmw < 85_000.0
    assert upper.p_outflow > 60_000.0
    assert lower.p_outflow < 15_000.0
    assert upper.vmax > 40.0
    assert lower.vmax > 2.0 * upper.vmax

    # 2. Pin (sst=304.0, ck_cd=5.75) against independent brentq oracle (Fable R4 #1 & Astra #1)
    from fixtures import SoundingFixture

    fx_304 = SoundingFixture("bistable_304", 304.0, 101_000.0, p_lvls, t_env, r_env)
    u_304 = potential_intensity(
        sst=304.0,
        msl=101_000.0,
        p=p_lvls,
        t=t_env,
        mixing_ratio=r_env,
        options=PotentialIntensityOptions(ck_cd=5.75, equilibrium="upper"),
        diagnostics=True,
    )
    l_304 = potential_intensity(
        sst=304.0,
        msl=101_000.0,
        p=p_lvls,
        t=t_env,
        mixing_ratio=r_env,
        options=PotentialIntensityOptions(ck_cd=5.75, equilibrium="lower"),
        diagnostics=True,
    )
    vu_304, pu_304, _, _, prmw_u304 = oracle_potential_intensity(
        fx_304, ck_cd=5.75, bracket=(96_000.0, 98_500.0)
    )
    vl_304, pl_304, _, _, prmw_l304 = oracle_potential_intensity(
        fx_304, ck_cd=5.75, bracket=(50_000.0, 56_000.0)
    )
    assert u_304.status == PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA
    assert l_304.status in (
        PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA,
        PotentialIntensityStatus.OK_TOP_TRUNCATED,
    )
    assert u_304.diagnostics is not None and l_304.diagnostics is not None
    assert u_304.diagnostics.multiple_equilibria is True
    assert l_304.diagnostics.multiple_equilibria is True
    assert abs(u_304.diagnostics.residual) <= 1e-8
    assert abs(l_304.diagnostics.residual) <= 1e-8
    assert math.isclose(u_304.diagnostics.p_rmw, prmw_u304, rel_tol=1e-10)
    assert math.isclose(l_304.diagnostics.p_rmw, prmw_l304, rel_tol=1e-10)
    assert math.isclose(u_304.vmax, vu_304, rel_tol=1e-10)
    assert math.isclose(l_304.vmax, vl_304, rel_tol=1e-10)
    assert math.isclose(u_304.pmin, pu_304, rel_tol=1e-10)
    assert math.isclose(l_304.pmin, pl_304, rel_tol=1e-10)

    # 3. Pin (sst=306.0, ck_cd=3.8) where F dips negative just above the first deep probe
    #    across a shallow-to-deep outflow shift (Astra R5 #1), plus Fable R7 #3 narrow pairs!
    fx_306 = SoundingFixture("bistable_306", 306.0, 101_000.0, p_lvls, t_env, r_env)
    u_306 = potential_intensity(
        sst=306.0,
        msl=101_000.0,
        p=p_lvls,
        t=t_env,
        mixing_ratio=r_env,
        options=PotentialIntensityOptions(ck_cd=3.8, equilibrium="upper"),
        diagnostics=True,
    )
    l_306 = potential_intensity(
        sst=306.0,
        msl=101_000.0,
        p=p_lvls,
        t=t_env,
        mixing_ratio=r_env,
        options=PotentialIntensityOptions(ck_cd=3.8, equilibrium="lower"),
        diagnostics=True,
    )
    vu_306, pu_306, _, _, prmw_u306 = oracle_potential_intensity(
        fx_306, ck_cd=3.8, bracket=(89_500.0, 91_000.0)
    )
    vl_306, pl_306, _, _, prmw_l306 = oracle_potential_intensity(
        fx_306, ck_cd=3.8, bracket=(74_000.0, 74_100.0)
    )
    assert u_306.status == PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA
    assert l_306.status == PotentialIntensityStatus.OK_TOP_TRUNCATED
    assert u_306.diagnostics is not None and l_306.diagnostics is not None
    assert u_306.diagnostics.multiple_equilibria is True
    assert l_306.diagnostics.multiple_equilibria is True
    assert abs(u_306.diagnostics.residual) <= 1e-8
    assert abs(l_306.diagnostics.residual) <= 1e-8
    assert math.isclose(u_306.diagnostics.p_rmw, prmw_u306, rel_tol=1e-10)
    assert math.isclose(l_306.diagnostics.p_rmw, prmw_l306, rel_tol=1e-10)
    assert math.isclose(u_306.vmax, vu_306, rel_tol=1e-10)
    assert math.isclose(l_306.vmax, vl_306, rel_tol=1e-10)
    assert math.isclose(u_306.pmin, pu_306, rel_tol=1e-10)
    assert math.isclose(l_306.pmin, pl_306, rel_tol=1e-10)

    for sst_pin, ck_pin, exp_hi_pa, exp_lo_pa in (
        (307.5, 3.0, 88_881.52, 73_161.90),
        (303.0, 6.25, 97_481.08, 54_111.87),
        (302.5, 6.75, 97_509.59, 53_925.82),
        (302.0, 7.25, 97_578.68, 54_063.12),
    ):
        up_p = potential_intensity(
            sst=sst_pin,
            msl=101_000.0,
            p=p_lvls,
            t=t_env,
            mixing_ratio=r_env,
            options=PotentialIntensityOptions(ck_cd=ck_pin, equilibrium="upper"),
            diagnostics=True,
        )
        lo_p = potential_intensity(
            sst=sst_pin,
            msl=101_000.0,
            p=p_lvls,
            t=t_env,
            mixing_ratio=r_env,
            options=PotentialIntensityOptions(ck_cd=ck_pin, equilibrium="lower"),
            diagnostics=True,
        )
        assert up_p.diagnostics is not None and lo_p.diagnostics is not None
        assert up_p.diagnostics.multiple_equilibria is True
        assert lo_p.diagnostics.multiple_equilibria is True
        assert abs(up_p.diagnostics.residual) <= 1e-8
        assert abs(lo_p.diagnostics.residual) <= 1e-8
        assert math.isclose(up_p.diagnostics.p_rmw, exp_hi_pa, abs_tol=0.1)
        assert math.isclose(lo_p.diagnostics.p_rmw, exp_lo_pa, abs_tol=0.1)

    multi_grid_count = 0
    for sst_g in (302.0, 304.0, 306.0):
        for ck_g in (4.5, 5.25, 5.75, 6.5):
            ug = potential_intensity(
                sst=sst_g,
                msl=101_000.0,
                p=p_lvls,
                t=t_env,
                mixing_ratio=r_env,
                options=PotentialIntensityOptions(ck_cd=ck_g, equilibrium="upper"),
                diagnostics=True,
            )
            if ug.diagnostics is not None and ug.diagnostics.multiple_equilibria:
                multi_grid_count += 1
                lg = potential_intensity(
                    sst=sst_g,
                    msl=101_000.0,
                    p=p_lvls,
                    t=t_env,
                    mixing_ratio=r_env,
                    options=PotentialIntensityOptions(ck_cd=ck_g, equilibrium="lower"),
                    diagnostics=True,
                )
                assert lg.diagnostics is not None
                assert abs(lg.diagnostics.residual) <= 1e-7
                assert lg.diagnostics.p_rmw < ug.diagnostics.p_rmw - 1000.0
    assert multi_grid_count >= 3

    # 4. Zero-PI at ambient MSL with a deeper positive equilibrium preserves ZERO_NO_BUOYANCY
    # on upper while recording diagnostics.multiple_equilibria == True (Fable R4 #3)!
    b_zero = np.where(p_lvls >= 14_000.0, -0.5, -25.0)
    t_zero = np.array(
        [
            (tv_par[j] - b_zero[j]) / ((1.0 + r_env[j] / EMANUEL_THERMO.eps) / (1.0 + r_env[j]))
            for j in range(len(p_lvls))
        ]
    )
    t_zero[0] = 303.0
    u_zero = potential_intensity(
        sst=301.0,
        msl=101_000.0,
        p=p_lvls,
        t=t_zero,
        mixing_ratio=r_env,
        options=PotentialIntensityOptions(ck_cd=10.0, equilibrium="upper"),
        diagnostics=True,
    )
    l_zero = potential_intensity(
        sst=301.0,
        msl=101_000.0,
        p=p_lvls,
        t=t_zero,
        mixing_ratio=r_env,
        options=PotentialIntensityOptions(ck_cd=10.0, equilibrium="lower"),
        diagnostics=True,
    )
    assert u_zero.status == PotentialIntensityStatus.ZERO_NO_BUOYANCY
    assert u_zero.vmax == 0.0 and u_zero.pmin == 101_000.0
    assert u_zero.diagnostics is not None and u_zero.diagnostics.multiple_equilibria is True
    assert l_zero.status == PotentialIntensityStatus.OK_TOP_TRUNCATED
    assert l_zero.diagnostics is not None and l_zero.diagnostics.multiple_equilibria is True
    assert abs(l_zero.diagnostics.residual) <= 1e-8
    assert math.isclose(l_zero.diagnostics.p_rmw, 55_198.42, abs_tol=0.1)

    with pytest.raises(ValueError, match="equilibrium"):
        PotentialIntensityOptions(equilibrium="middle")  # type: ignore[arg-type]


def test_supersaturated_boundary_launch_level_crossing_continuity():
    """Near-saturated boundary parcel crossing 950 hPa stays C0 continuous (Astra R4 #1)."""
    fx = SOUNDING_FIXTURES["francine_issue77"]
    r_mod = fx.r.copy()
    r_mod[0] = 0.02046101792742231  # 99% RH at 1000 hPa -> slightly supersaturated at p_msl

    r_lo = potential_intensity(
        sst=303.0700, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=r_mod, diagnostics=True
    )
    r_mid = potential_intensity(
        sst=303.0701, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=r_mod, diagnostics=True
    )
    r_hi = potential_intensity(
        sst=303.0702, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=r_mod, diagnostics=True
    )
    for res in (r_lo, r_mid, r_hi):
        assert res.status == PotentialIntensityStatus.OK
        assert res.diagnostics is not None
        assert abs(res.diagnostics.residual) <= 1e-8
    assert r_lo.diagnostics.p_rmw > 95_000.0 > r_mid.diagnostics.p_rmw > r_hi.diagnostics.p_rmw
    assert r_lo.vmax < r_mid.vmax < r_hi.vmax
    assert math.isclose(r_mid.diagnostics.p_rmw, 94_999.95187, abs_tol=1e-3)
    assert math.isclose(r_mid.vmax, 69.51588, abs_tol=1e-3)


def test_humidity_supersaturation_elevated_sounding_and_negative_q_screen():
    """Verify environmental humidity screen, elevated launch equilibration, and negative-q rule."""
    import json
    from pathlib import Path

    from tcpyPI.thermodynamics import mixing_ratio as calc_mr
    from tcpyPI.thermodynamics import saturation_vapor_pressure

    fx = SOUNDING_FIXTURES["francine_issue77"]

    # 1. Gross mid/upper-level spike (r = 0.5 kg/kg) -> UNPHYSICAL_INPUT; mild 1.15 * e_s -> OK
    r_corrupt = fx.r.copy()
    r_corrupt[10] = 0.5
    res_corrupt = potential_intensity(
        sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=r_corrupt
    )
    assert res_corrupt.status == PotentialIntensityStatus.UNPHYSICAL_INPUT

    r_mild = fx.r.copy()
    es_10 = saturation_vapor_pressure(float(fx.t[10]), EMANUEL_THERMO)
    r_mild[10] = calc_mr(1.15 * es_10, float(fx.p[10]), EMANUEL_THERMO)
    res_mild = potential_intensity(sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=r_mild)
    assert res_mild.status == PotentialIntensityStatus.OK

    # 2. Upper-air g/kg-as-kg/kg unit error below 10 g/kg (175 hPa r * 1000 = 0.00521 kg/kg at
    #    215.33 K -> e/e_s = 58.36 on era5_multiroot_hawaii_feb_1995) -> UNPHYSICAL_INPUT,
    #    while cold-level sensor noise within 0.5 g/kg (3e-4 kg/kg at 100 hPa) -> OK (Astra R6 #1)
    corpus_entries = {
        e["id"]: e
        for e in json.loads(
            (Path(__file__).parent / "data" / "exotic_soundings.json").read_text(encoding="utf-8")
        )["entries"]
    }
    hw = corpus_entries["era5_multiroot_hawaii_feb_1995"]
    p_hw = np.asarray(hw["p_pa"], dtype=np.float64)
    t_hw = np.asarray(hw["t_k"], dtype=np.float64)
    q_hw = np.asarray(hw["humidity"], dtype=np.float64)
    r_hw = q_hw / (1.0 - q_hw)
    hw_clean = potential_intensity(
        sst=float(hw["sst_k"]),
        msl=float(hw["msl_pa"]),
        p=p_hw,
        t=t_hw,
        mixing_ratio=r_hw,
        options=PotentialIntensityOptions(equilibrium="lower"),
    )
    assert hw_clean.status == PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA

    r_hw_175_bad = r_hw.copy()
    r_hw_175_bad[int(np.where(p_hw == 17_500.0)[0][0])] *= 1000.0
    hw_bad = potential_intensity(
        sst=float(hw["sst_k"]),
        msl=float(hw["msl_pa"]),
        p=p_hw,
        t=t_hw,
        mixing_ratio=r_hw_175_bad,
        options=PotentialIntensityOptions(equilibrium="lower"),
    )
    assert hw_bad.status == PotentialIntensityStatus.UNPHYSICAL_INPUT

    r_cold_noise = fx.r.copy()
    r_cold_noise[int(np.where(fx.p == 10_000.0)[0][0])] = 3e-4  # 0.3 g/kg at 100 hPa (-79 C)
    res_cold_noise = potential_intensity(
        sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=r_cold_noise
    )
    assert res_cold_noise.status == PotentialIntensityStatus.OK

    # 3. Unsaturated elevated sounding (450-50 hPa retained, 90% RH at 450 hPa, msl=1010 hPa):
    #    observed humidity passes prepare_sounding and model-generated eyewall boundary parcel
    #    equilibrates cleanly via equilibrate_parcel_launch without UNPHYSICAL_INPUT (Astra R7 #1)!
    fx_ex = SOUNDING_FIXTURES["example"]
    keep_450 = fx_ex.p <= 45_000.0
    p_450 = fx_ex.p[keep_450]
    t_450 = fx_ex.t[keep_450]
    r_450 = fx_ex.r[keep_450].copy()
    es_450 = saturation_vapor_pressure(float(t_450[0]), EMANUEL_THERMO)
    r_450[0] = calc_mr(0.90 * es_450, float(p_450[0]), EMANUEL_THERMO)
    res_elev_450 = potential_intensity(
        sst=fx_ex.sst, msl=fx_ex.msl, p=p_450, t=t_450, mixing_ratio=r_450
    )
    assert res_elev_450.status == PotentialIntensityStatus.OK_TOP_TRUNCATED
    assert res_elev_450.vmax > 100.0

    # 4. Slightly negative ERA5 spectral-ringing humidity (-1.5e-6 kg/kg) returns UNPHYSICAL_INPUT
    #    unless clipped to zero (Fable R9 #1)!
    q_ex = fx_ex.r / (1.0 + fx_ex.r)
    q_neg = q_ex.copy()
    q_neg[int(np.where(fx_ex.p == 40_000.0)[0][0])] = -1.5e-6
    res_q_neg = potential_intensity(
        sst=fx_ex.sst, msl=fx_ex.msl, p=fx_ex.p, t=fx_ex.t, specific_humidity=q_neg
    )
    res_q_clip = potential_intensity(
        sst=fx_ex.sst,
        msl=fx_ex.msl,
        p=fx_ex.p,
        t=fx_ex.t,
        specific_humidity=np.clip(q_neg, 0.0, None),
    )
    assert res_q_neg.status == PotentialIntensityStatus.UNPHYSICAL_INPUT
    assert res_q_clip.status == PotentialIntensityStatus.OK
    assert res_q_clip.vmax > 70.0


def test_evaluation_budget_no_ck_cd_cliff_and_clean_public_signature():
    """Guard against ck_cd > 1.0 or equilibrium='lower' cost cliffs and private signature leaks."""
    import inspect

    assert "_units_verified" not in inspect.signature(potential_intensity).parameters

    for name in ("example", "francine_issue77", "arabian_sea"):
        fx = SOUNDING_FIXTURES[name]
        for ck in (0.9, 1.0001, 1.1, 1.5):
            res_u = potential_intensity(
                sst=fx.sst,
                msl=fx.msl,
                p=fx.p,
                t=fx.t,
                mixing_ratio=fx.r,
                options=PotentialIntensityOptions(ck_cd=ck, equilibrium="upper"),
                diagnostics=True,
            )
            assert res_u.diagnostics is not None
            assert int(res_u.diagnostics.evaluations) <= 12, (
                name,
                ck,
                res_u.diagnostics.evaluations,
            )

        res_l = potential_intensity(
            sst=fx.sst,
            msl=fx.msl,
            p=fx.p,
            t=fx.t,
            mixing_ratio=fx.r,
            options=PotentialIntensityOptions(ck_cd=0.9, equilibrium="lower"),
            diagnostics=True,
        )
        assert res_l.diagnostics is not None
        assert int(res_l.diagnostics.evaluations) <= 30, (name, res_l.diagnostics.evaluations)


def test_multiroot_screen_and_jump_helpers_directly():
    """Directly test interval_newton_search on single-root and bimodal ERA5 multi-root profiles."""
    import json
    from pathlib import Path

    from tcpyPI._batch import (
        _DISTINCT_ROOT_SEP_PA,
        ColumnContext,
        _bracket_eyewall_pressure,
        _eval_ctx_residual,
        _refine_eyewall_root,
        compute_p_floor,
        interval_newton_search,
    )
    from tcpyPI.parcel import lift_parcel_prepared, prepare_sounding
    from tcpyPI.thermodynamics import saturation_vapor_pressure, vapor_pressure

    def _make_ctx(
        sst: float, msl: float, p: np.ndarray, t: np.ndarray, r: np.ndarray
    ) -> ColumnContext:
        opts = PotentialIntensityOptions()._to_kernel_options()
        env, code = prepare_sounding(
            p, t, r, opts.p_top, False, False, EMANUEL_THERMO, np.empty(0), False
        )
        assert code == 0
        es_sst = saturation_vapor_pressure(sst, EMANUEL_THERMO)
        ev_sfc = vapor_pressure(env.R[0], msl, EMANUEL_THERMO)
        amb = lift_parcel_prepared(env.T[0], env.R[0], env.p[0], env, False, EMANUEL_THERMO)
        p_fl = compute_p_floor(es_sst, ev_sfc, env, opts.p_rmw_min)
        return ColumnContext(
            sst=sst,
            es_sst=es_sst,
            ev_surface=ev_sfc,
            env=env,
            cape_ambient=amb.cape,
            p_msl=msl,
            p_floor=p_fl,
            opts=opts,
            thermo=EMANUEL_THERMO,
        )

    # 1. Ordinary deep-tropical profile MUST be certified single-root on [p_floor, root0 - 1 Pa]
    fx = SOUNDING_FIXTURES["example"]
    ctx_single = _make_ctx(fx.sst, fx.msl, fx.p, fx.t, fx.r)
    f0, s0 = _eval_ctx_residual(fx.msl, ctx_single)
    brk0 = _bracket_eyewall_pressure(fx.msl, f0, s0, ctx_single)
    root0 = _refine_eyewall_root(brk0, ctx_single)
    found_single, _, ev_single = interval_newton_search(
        ctx_single.p_floor,
        0.0,
        root0.state_best,
        False,
        root0.p_rmw,
        root0.f_rmw,
        root0.state_best,
        False,
        root0.p_rmw - _DISTINCT_ROOT_SEP_PA,
        ctx_single,
    )
    assert found_single is False
    assert 1 <= ev_single <= 8

    # 2. Bimodal ERA5 multi-root profile MUST have its deeper root isolated by interval-Newton!
    corpus_path = Path(__file__).parent / "data" / "exotic_soundings.json"
    entries = {e["id"]: e for e in json.loads(corpus_path.read_text(encoding="utf-8"))["entries"]}
    ent = entries["era5_multiroot_mozambique_channel_aug_2020"]
    q_arr = np.asarray(ent["humidity"], dtype=np.float64)
    r_arr = q_arr / (1.0 - q_arr)
    ctx_bi = _make_ctx(
        float(ent["sst_k"]),
        float(ent["msl_pa"]),
        np.asarray(ent["p_pa"], dtype=np.float64),
        np.asarray(ent["t_k"], dtype=np.float64),
        r_arr,
    )
    fb, sb = _eval_ctx_residual(ctx_bi.p_msl, ctx_bi)
    brkb = _bracket_eyewall_pressure(ctx_bi.p_msl, fb, sb, ctx_bi)
    rootb = _refine_eyewall_root(brkb, ctx_bi)
    found_multi, r_deep, extra_ev = interval_newton_search(
        ctx_bi.p_floor,
        0.0,
        rootb.state_best,
        False,
        rootb.p_rmw,
        rootb.f_rmw,
        rootb.state_best,
        False,
        rootb.p_rmw - _DISTINCT_ROOT_SEP_PA,
        ctx_bi,
    )
    assert found_multi is True
    assert r_deep.err == 0
    assert rootb.p_rmw - r_deep.p_rmw > _DISTINCT_ROOT_SEP_PA
    assert 1 <= extra_ev <= 40


def test_numba_disabled_pure_python_fallback_parity():
    """Verify pure-Python fallback parity across all 13 fixtures and two option sets (Fable R10)."""
    import json

    names = sorted(SOUNDING_FIXTURES.keys())
    opt_sets = [
        PotentialIntensityOptions(),
        PotentialIntensityOptions(pseudo_adiabatic=True, ck_cd=1.5),
    ]
    expected: list[dict[str, object]] = []
    for opt_idx, opts in enumerate(opt_sets):
        for name in names:
            fx = SOUNDING_FIXTURES[name]
            r = potential_intensity(
                sst=fx.sst,
                msl=fx.msl,
                p=fx.p,
                t=fx.t,
                mixing_ratio=fx.r,
                options=opts,
                diagnostics=True,
            )
            assert r.diagnostics is not None
            expected.append(
                {
                    "opt_idx": opt_idx,
                    "name": name,
                    "vmax": float(r.vmax),
                    "pmin": float(r.pmin),
                    "t_outflow": float(r.t_outflow),
                    "p_outflow": float(r.p_outflow),
                    "status": int(r.status),
                    "p_rmw": float(r.diagnostics.p_rmw),
                    "evaluations": int(r.diagnostics.evaluations),
                    "multiple_equilibria": bool(r.diagnostics.multiple_equilibria),
                }
            )

    repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    env = os.environ.copy()
    env["TCPYPI_DISABLE_NUMBA"] = "1"
    env["PYTHONPATH"] = (
        f"{os.path.join(repo_root, 'src')}{os.pathsep}{os.path.join(repo_root, 'tests')}"
    )
    code = "\n".join(
        [
            "import json, sys",
            "sys.path.insert(0, 'tests')",
            "from fixtures import SOUNDING_FIXTURES",
            "from tcpyPI import PotentialIntensityOptions, potential_intensity",
            "from tcpyPI._numba import NUMBA_DISABLED",
            "assert NUMBA_DISABLED",
            "names = sorted(SOUNDING_FIXTURES.keys())",
            "opts_list = [",
            "    PotentialIntensityOptions(),",
            "    PotentialIntensityOptions(pseudo_adiabatic=True, ck_cd=1.5),",
            "]",
            "rows = []",
            "for oi, opts in enumerate(opts_list):",
            "    for nm in names:",
            "        fx = SOUNDING_FIXTURES[nm]",
            "        r = potential_intensity(",
            "            sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r,",
            "            options=opts, diagnostics=True,",
            "        )",
            "        rows.append({",
            "            'opt_idx': oi, 'name': nm, 'vmax': float(r.vmax),",
            "            'pmin': float(r.pmin), 't_outflow': float(r.t_outflow),",
            "            'p_outflow': float(r.p_outflow), 'status': int(r.status),",
            "            'p_rmw': float(r.diagnostics.p_rmw),",
            "            'evaluations': int(r.diagnostics.evaluations),",
            "            'multiple_equilibria': bool(r.diagnostics.multiple_equilibria),",
            "        })",
            "print(json.dumps(rows))",
        ]
    )
    proc = subprocess.run(
        [sys.executable, "-c", code],
        env=env,
        check=True,
        capture_output=True,
        text=True,
    )
    actual = json.loads(proc.stdout.strip())
    assert len(actual) == len(expected)
    for exp, act in zip(expected, actual, strict=True):
        assert act["opt_idx"] == exp["opt_idx"] and act["name"] == exp["name"]
        assert act["status"] == exp["status"]
        assert act["evaluations"] == exp["evaluations"]
        assert act["multiple_equilibria"] == exp["multiple_equilibria"]
        for key in ("vmax", "pmin", "t_outflow", "p_outflow", "p_rmw"):
            ev = float(exp[key])  # type: ignore[arg-type]
            av = float(act[key])
            if math.isnan(ev):
                assert math.isnan(av)
            else:
                assert math.isclose(av, ev, rel_tol=1e-14, abs_tol=0.0)


def test_numba_cross_module_source_edit_invalidates_cache(tmp_path):
    """Per-dispatcher cache invalidates across writable, NUMBA_CACHE_DIR, & read-only installs."""
    import shutil
    from pathlib import Path

    from tcpyPI._numba import NUMBA_DISABLED

    if NUMBA_DISABLED:
        pytest.skip("Numba JIT disabled via TCPYPI_DISABLE_NUMBA=1.")

    repo_root = Path(__file__).resolve().parent.parent
    pkg_root = tmp_path / "pkg"
    ro_root = tmp_path / "ro_pkg"
    shutil.copytree(repo_root / "src" / "tcpyPI", pkg_root / "tcpyPI")
    shutil.copytree(repo_root / "src" / "tcpyPI", ro_root / "tcpyPI")
    for root in (pkg_root, ro_root):
        pycache = root / "tcpyPI" / "__pycache__"
        if pycache.exists():
            shutil.rmtree(pycache)
    # Seed a legacy nbcache-* dir in pkg_root to verify _prune_legacy_intree_nbcache_dirs().
    legacy_nb = pkg_root / "tcpyPI" / "__pycache__" / "nbcache-deadbeef"
    legacy_nb.mkdir(parents=True)

    nb_cache = tmp_path / "nbcache"
    nb_cache.mkdir()
    xdg_cache = tmp_path / "xdg_cache"
    xdg_cache.mkdir()
    fake_home = tmp_path / "home"
    fake_home.mkdir()

    def _set_tree_mode(root_dir: Path, dir_mode: int, file_mode: int) -> None:
        if dir_mode & 0o200:
            root_dir.chmod(dir_mode)
            for p in root_dir.rglob("*"):
                p.chmod(dir_mode if p.is_dir() else file_mode)
        else:
            for p in sorted(root_dir.rglob("*"), reverse=True):
                p.chmod(dir_mode if p.is_dir() else file_mode)
            root_dir.chmod(dir_mode)

    base_env = os.environ.copy()
    base_env.pop("TCPYPI_DISABLE_NUMBA", None)
    base_env.pop("TCPYPI_DISABLE_NUMBA_CACHE", None)
    base_env.pop("NUMBA_CACHE_DIR", None)
    base_env["PYTHONPATH"] = f"{pkg_root}{os.pathsep}{repo_root / 'tests'}"

    env_shared = {**base_env, "NUMBA_CACHE_DIR": str(nb_cache)}
    env_ro = {
        **base_env,
        "PYTHONPATH": f"{ro_root}{os.pathsep}{repo_root / 'tests'}",
        "XDG_CACHE_HOME": str(xdg_cache),
        "HOME": str(fake_home),
    }

    probe = (
        "from fixtures import SOUNDING_FIXTURES; "
        "import tcpyPI; "
        "fx = SOUNDING_FIXTURES['example']; "
        "r = tcpyPI.potential_intensity("
        "sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r); "
        "print(int(r.status))"
    )
    target = "if ev_j >= pj or _has_unphysical_supersaturation(tj, rj, pj, ev_j, thermo):"

    try:
        _set_tree_mode(ro_root / "tcpyPI", 0o555, 0o444)
        # Windows os.chmod does not revoke directory write permission (and POSIX root bypasses
        # mode bits); only assert the read-only fallback when the tree is genuinely non-writable.
        ro_enforced = not os.access(ro_root / "tcpyPI", os.W_OK)

        # 1. Populate writable in-tree, explicit NUMBA_CACHE_DIR, and (if supported) read-only XDG!
        out1_intree = subprocess.run(
            [sys.executable, "-c", probe], env=base_env, check=True, capture_output=True, text=True
        )
        out1_shared = subprocess.run(
            [sys.executable, "-c", probe],
            env=env_shared,
            check=True,
            capture_output=True,
            text=True,
        )
        assert int(out1_intree.stdout.strip()) == int(PotentialIntensityStatus.OK)
        assert int(out1_shared.stdout.strip()) == int(PotentialIntensityStatus.OK)
        assert not legacy_nb.exists()
        assert len(list((pkg_root / "tcpyPI" / "__pycache__").glob("*.nbi"))) > 0
        assert len(list(nb_cache.rglob("*.nbi"))) > 0
        if ro_enforced:
            out1_ro = subprocess.run(
                [sys.executable, "-c", probe],
                env=env_ro,
                check=True,
                capture_output=True,
                text=True,
            )
            assert int(out1_ro.stdout.strip()) == int(PotentialIntensityStatus.OK)
            user_nbis = list(xdg_cache.rglob("*.nbi")) + list(fake_home.rglob("*.nbi"))
            assert len(user_nbis) > 0

        # 2. Mutate parcel.py alone (leaving _batch.py untouched) and re-run!
        roots_to_mutate = (pkg_root, ro_root) if ro_enforced else (pkg_root,)
        for root_mod in roots_to_mutate:
            if root_mod is ro_root:
                _set_tree_mode(ro_root / "tcpyPI", 0o755, 0o644)
            parcel_copy = root_mod / "tcpyPI" / "parcel.py"
            src_txt = parcel_copy.read_text(encoding="utf-8")
            assert target in src_txt
            parcel_copy.write_text(src_txt.replace(target, "if True:"), encoding="utf-8")
            if root_mod is ro_root:
                _set_tree_mode(ro_root / "tcpyPI", 0o555, 0o444)

        out2_intree = subprocess.run(
            [sys.executable, "-c", probe], env=base_env, check=True, capture_output=True, text=True
        )
        out2_shared = subprocess.run(
            [sys.executable, "-c", probe],
            env=env_shared,
            check=True,
            capture_output=True,
            text=True,
        )
        assert int(out2_intree.stdout.strip()) == int(PotentialIntensityStatus.UNPHYSICAL_INPUT)
        assert int(out2_shared.stdout.strip()) == int(PotentialIntensityStatus.UNPHYSICAL_INPUT)
        if ro_enforced:
            out2_ro = subprocess.run(
                [sys.executable, "-c", probe],
                env=env_ro,
                check=True,
                capture_output=True,
                text=True,
            )
            assert int(out2_ro.stdout.strip()) == int(PotentialIntensityStatus.UNPHYSICAL_INPUT)

        # 3. Concurrent submodule imports must never mutate global numba.config.CACHE_DIR!
        ext_dir = tmp_path / "ext_pkg"
        ext_dir.mkdir()
        (ext_dir / "ext_numba_user.py").write_text(
            "import numba\n\n@numba.njit(cache=True)\ndef add1(x):\n    return x + 1.0\n",
            encoding="utf-8",
        )
        env_race = {
            **env_shared,
            "PYTHONPATH": f"{ext_dir}{os.pathsep}{env_shared['PYTHONPATH']}",
        }
        race_code = "\n".join(
            [
                "import importlib, threading, numba",
                "before = numba.config.CACHE_DIR",
                "bar = threading.Barrier(3)",
                "errs = []",
                "def _imp(mod):",
                "    try:",
                "        bar.wait()",
                "        m = importlib.import_module(mod)",
                "        if mod == 'ext_numba_user':",
                "            assert m.add1(2.0) == 3.0",
                "        assert numba.config.CACHE_DIR == before",
                "    except BaseException as exc:",
                "        errs.append(repr(exc))",
                "ts = [",
                "    threading.Thread(target=_imp, args=('tcpyPI.legacy',)),",
                "    threading.Thread(target=_imp, args=('tcpyPI._survey',)),",
                "    threading.Thread(target=_imp, args=('ext_numba_user',)),",
                "]",
                "for t in ts: t.start()",
                "for t in ts: t.join()",
                "assert not errs, errs",
                "assert numba.config.CACHE_DIR == before",
                "print('OK')",
            ]
        )
        race_out = subprocess.run(
            [sys.executable, "-c", race_code],
            env=env_race,
            check=True,
            capture_output=True,
            text=True,
        )
        assert race_out.stdout.strip() == "OK"
        assert len(list(nb_cache.rglob("ext_numba_user.add1*.nbi"))) == 1
    finally:
        _set_tree_mode(ro_root / "tcpyPI", 0o755, 0o644)


def test_certified_interval_newton_bounds_and_adversarial_counterexamples():
    """Verify zeroth/first-order interval enclosures and pin DE adversarial edge cases."""
    from tcpyPI._batch import (
        ColumnContext,
        _eval_ctx_residual,
        _same_smooth_regime,
        compute_p_floor,
        exact_dg_dp_bounds_smooth,
        exact_g_interval_bounds,
        fast_g_lower_bound,
    )
    from tcpyPI.parcel import lift_parcel_prepared, prepare_sounding
    from tcpyPI.solvers import solve_saturated_temperature
    from tcpyPI.thermodynamics import (
        density_temperature,
        saturation_vapor_pressure,
        total_entropy,
        vapor_pressure,
    )

    # 1. Adversarial DE Counterexample Class 1 (dissipative_heating=False bistability with low
    #    dry Carnot ratio gamma_max = 0.706 <= 0.80 and small outflow_gap = 8 K <= 30 K):
    p_de1 = np.array([100_000.0, 80_000.0, 65_000.0, 45_000.0, 20_000.0, 12_000.0])
    t_de1 = np.array([325.92, 331.10, 324.48, 272.13, 273.38, 265.13])
    r_de1 = np.array([0.0128, 0.001, 0.0, 0.0, 0.0, 0.0])
    u_de1 = potential_intensity(
        sst=311.64,
        msl=101_000.0,
        p=p_de1,
        t=t_de1,
        mixing_ratio=r_de1,
        options=PotentialIntensityOptions(
            ck_cd=8.057,
            dissipative_heating=False,
            pseudo_adiabatic=True,
            p_top=12_000.0,
            equilibrium="upper",
        ),
        diagnostics=True,
    )
    l_de1 = potential_intensity(
        sst=311.64,
        msl=101_000.0,
        p=p_de1,
        t=t_de1,
        mixing_ratio=r_de1,
        options=PotentialIntensityOptions(
            ck_cd=8.057,
            dissipative_heating=False,
            pseudo_adiabatic=True,
            p_top=12_000.0,
            equilibrium="lower",
        ),
        diagnostics=True,
    )
    assert u_de1.status == PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA
    assert l_de1.status == PotentialIntensityStatus.OK_TOP_TRUNCATED
    assert u_de1.diagnostics is not None and l_de1.diagnostics is not None
    assert u_de1.diagnostics.multiple_equilibria is True
    assert l_de1.diagnostics.multiple_equilibria is True
    assert abs(u_de1.diagnostics.residual) <= 1e-8
    assert abs(l_de1.diagnostics.residual) <= 1e-8
    assert math.isclose(u_de1.diagnostics.p_rmw, 100_927.66, abs_tol=0.1)
    assert math.isclose(l_de1.diagnostics.p_rmw, 75_591.81, abs_tol=0.1)

    # 2. Adversarial DE Counterexample Class 2a (cat == 0 clamp kink inside a single smooth regime)
    #    and Class 2b (reversible condensate-loading S-inflection with 2 interior extrema on a
    #    knot-free, constant-regime, cat > 0 cell):
    p_de2a = np.array([100_000.0, 50_000.0, 10_000.0])
    t_de2a = np.array([333.66, 296.11, 197.65])
    r_de2a = np.array([0.0121, 0.001, 0.00001])
    env_2a, _ = prepare_sounding(
        p_de2a, t_de2a, r_de2a, 10_000.0, False, False, EMANUEL_THERMO, np.empty(0), False
    )
    es_2a = saturation_vapor_pressure(299.61, EMANUEL_THERMO)
    ev_2a = vapor_pressure(env_2a.R[0], 101_000.0, EMANUEL_THERMO)
    amb_2a = lift_parcel_prepared(env_2a.T[0], env_2a.R[0], env_2a.p[0], env_2a, True)
    pfl_2a = compute_p_floor(es_2a, ev_2a, env_2a, 0.0)
    ctx_2a = ColumnContext(
        299.61,
        es_2a,
        ev_2a,
        env_2a,
        amb_2a.cape,
        101_000.0,
        pfl_2a,
        PotentialIntensityOptions(
            ck_cd=11.427, pseudo_adiabatic=True, p_top=10_000.0
        )._to_kernel_options(),
        EMANUEL_THERMO,
    )
    _, s_2a_lo = _eval_ctx_residual(22_000.0, ctx_2a)
    _, s_2a_hi = _eval_ctx_residual(48_000.0, ctx_2a)
    # Crossing the cat == 0 clamp kink inside [22000, 48000] MUST return ok=False to force split!
    _, _, ok_kink = exact_dg_dp_bounds_smooth(22_000.0, s_2a_lo, 48_000.0, s_2a_hi, ctx_2a)
    assert not ok_kink

    p_de2b = np.array([100_000.0, 70_000.0, 35_000.0, 10_000.0])
    t_de2b = np.array([284.63, 326.24, 304.95, 233.90])
    r_de2b = np.array([0.002098, 0.008365, 5e-4, 1e-5])
    env_2b, _ = prepare_sounding(
        p_de2b, t_de2b, r_de2b, 10_000.0, False, False, EMANUEL_THERMO, np.empty(0), False
    )
    es_2b = saturation_vapor_pressure(324.10, EMANUEL_THERMO)
    ev_2b = vapor_pressure(env_2b.R[0], 101_000.0, EMANUEL_THERMO)
    amb_2b = lift_parcel_prepared(env_2b.T[0], env_2b.R[0], env_2b.p[0], env_2b, False)
    pfl_2b = compute_p_floor(es_2b, ev_2b, env_2b, 0.0)
    ctx_2b = ColumnContext(
        324.10,
        es_2b,
        ev_2b,
        env_2b,
        amb_2b.cape,
        101_000.0,
        pfl_2b,
        PotentialIntensityOptions(
            ck_cd=8.221, pseudo_adiabatic=False, p_top=10_000.0
        )._to_kernel_options(),
        EMANUEL_THERMO,
    )
    # Verify F'(p) genuinely changes sign twice on [70_100, 94_100] (non-unimodal smooth span!)
    # and exact_dg_dp_bounds_smooth encloses G'(p) with 1.0 in [dg_lo, dg_hi] on sub-spans!
    grid_2b = np.linspace(70_100.0, 94_100.0, 50)
    fs_2b = np.array([_eval_ctx_residual(float(gp), ctx_2b)[0] for gp in grid_2b])
    df_2b = np.diff(fs_2b)
    flips_2b = int(np.sum(df_2b[:-1] * df_2b[1:] < 0.0))
    assert flips_2b >= 2
    found_inflection_box = False
    for k_sub in range(len(grid_2b) - 1):
        ua_s, ub_s = float(grid_2b[k_sub]), float(grid_2b[k_sub + 1])
        _, sa_sub = _eval_ctx_residual(ua_s, ctx_2b)
        _, sb_sub = _eval_ctx_residual(ub_s, ctx_2b)
        dgl, dgh, ok_sub = exact_dg_dp_bounds_smooth(ua_s, sa_sub, ub_s, sb_sub, ctx_2b)
        assert ok_sub
        if dgl <= 1.0 <= dgh:
            found_inflection_box = True
    assert found_inflection_box
    u_2b = potential_intensity(
        sst=324.10,
        msl=101_000.0,
        p=p_de2b,
        t=t_de2b,
        mixing_ratio=r_de2b,
        options=PotentialIntensityOptions(
            ck_cd=8.221, pseudo_adiabatic=False, p_top=10_000.0, equilibrium="upper"
        ),
        diagnostics=True,
    )
    l_2b = potential_intensity(
        sst=324.10,
        msl=101_000.0,
        p=p_de2b,
        t=t_de2b,
        mixing_ratio=r_de2b,
        options=PotentialIntensityOptions(
            ck_cd=8.221, pseudo_adiabatic=False, p_top=10_000.0, equilibrium="lower"
        ),
        diagnostics=True,
    )
    assert u_2b.ok and l_2b.ok
    assert u_2b.diagnostics is not None and l_2b.diagnostics is not None
    assert u_2b.diagnostics.multiple_equilibria == l_2b.diagnostics.multiple_equilibria

    # 3. Verify zero enclosure violations across deep, capped, reversible-extreme, and fixture
    #    soundings for exact_g_interval_bounds, fast_g_lower_bound, and exact_dg_dp_bounds_smooth.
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

    p_lvls = np.geomspace(1000.0, 50.0, 55) * 100.0
    es_ref = saturation_vapor_pressure(305.0, EMANUEL_THERMO)
    r_ref = EMANUEL_THERMO.eps * es_ref / (95_000.0 - es_ref)
    s_ref = total_entropy(305.0, r_ref, 95_000.0, EMANUEL_THERMO)
    tv_par = np.empty_like(p_lvls)
    for j, pj in enumerate(p_lvls):
        tj, rj, _ = solve_saturated_temperature(s_ref, float(pj), r_ref, 260.0, EMANUEL_THERMO)
        tv_par[j] = density_temperature(tj, r_ref, rj, EMANUEL_THERMO)
    b_prof = np.where(
        p_lvls >= 65_000.0,
        18.0,
        np.where(p_lvls >= 45_000.0, -9.0, np.where(p_lvls >= 14_000.0, 4.2, -25.0)),
    )
    r_cap = np.zeros_like(p_lvls)
    r_cap[0] = 0.017
    t_cap = np.array(
        [
            (tv_par[j] - b_prof[j]) / ((1.0 + r_cap[j] / EMANUEL_THERMO.eps) / (1.0 + r_cap[j]))
            for j in range(len(p_lvls))
        ]
    )
    t_cap[0] = 299.0

    fx_ex = SOUNDING_FIXTURES["example"]
    fx_fr = SOUNDING_FIXTURES["francine_issue77"]
    cases = [
        (303.0, 101_000.0, p_deep, t_deep, r_deep, 3.2669, True, 50.0),
        (342.0, 101_000.0, p_deep, t_deep, r_deep, 1.8, False, 50.0),
        (305.0, 101_000.0, p_lvls, t_cap, r_cap, 5.75, False, 5000.0),
        (fx_ex.sst, fx_ex.msl, fx_ex.p, fx_ex.t, fx_ex.r, 1.5, False, 5000.0),
        (fx_fr.sst, fx_fr.msl, fx_fr.p, fx_fr.t, fx_fr.r, 0.9, False, 5000.0),
    ]

    rng = np.random.default_rng(20261207)
    smooth_checked = 0
    for sst, msl, p_arr, t_arr, r_arr, ck, pseudo, ptop in cases:
        opts = PotentialIntensityOptions(
            ck_cd=ck, pseudo_adiabatic=pseudo, p_top=ptop
        )._to_kernel_options()
        env, code = prepare_sounding(
            p_arr, t_arr, r_arr, ptop, False, False, EMANUEL_THERMO, np.empty(0), False
        )
        assert code == 0
        es = saturation_vapor_pressure(sst, EMANUEL_THERMO)
        ev = vapor_pressure(env.R[0], msl, EMANUEL_THERMO)
        amb = lift_parcel_prepared(env.T[0], env.R[0], env.p[0], env, pseudo, EMANUEL_THERMO)
        pfl = compute_p_floor(es, ev, env, 0.0)
        ctx = ColumnContext(sst, es, ev, env, amb.cape, msl, pfl, opts, EMANUEL_THERMO)

        for _ in range(35):
            u_r, v_r = sorted(rng.uniform(pfl, msl, size=2))
            if v_r - u_r <= 1.0:
                continue
            g_min_r, g_max_r, ok_g = exact_g_interval_bounds(float(u_r), float(v_r), ctx)
            g_fast_r, ok_f = fast_g_lower_bound(float(u_r), float(v_r), ctx)
            assert ok_g and ok_f
            for gp in np.linspace(u_r, v_r, 15):
                fg, _ = _eval_ctx_residual(float(gp), ctx)
                g_val = fg + float(gp)
                assert g_min_r <= g_val <= g_max_r
                assert g_fast_r <= g_val

        # Also test narrow sub-layer intervals to exercise exact_dg_dp_bounds_smooth!
        for j in range(len(env.p) - 1):
            p_hi_j = float(env.p[j]) - 1.0
            p_lo_j = max(pfl + 1.0, float(env.p[j + 1]) + 1.0)
            if p_hi_j - p_lo_j <= 20.0:
                continue
            u_s = p_lo_j + 0.2 * (p_hi_j - p_lo_j)
            v_s = min(p_hi_j - 1.0, u_s + 250.0)
            if v_s - u_s <= 5.0:
                continue
            _, su_s = _eval_ctx_residual(u_s, ctx)
            _, sv_s = _eval_ctx_residual(v_s, ctx)
            dg_lo, dg_hi, ok_d = exact_dg_dp_bounds_smooth(u_s, su_s, v_s, sv_s, ctx)
            if not ok_d:
                continue
            smooth_checked += 1
            for gp in np.linspace(u_s + 0.1 * (v_s - u_s), v_s - 0.1 * (v_s - u_s), 7):
                eps_p = 1e-4
                fp1, sp1 = _eval_ctx_residual(float(gp - eps_p), ctx)
                fp2, sp2 = _eval_ctx_residual(float(gp + eps_p), ctx)
                assert _same_smooth_regime(su_s, sp1) and _same_smooth_regime(su_s, sp2)
                gp_num = ((fp2 + float(gp + eps_p)) - (fp1 + float(gp - eps_p))) / (2.0 * eps_p)
                assert dg_lo - 1e-6 <= gp_num <= dg_hi + 1e-6

    assert smooth_checked >= 25

    # 4. Loud failure check (Fable R13 #4819915843): if interval_newton_search is called with an
    #    unphysical lower bound p_lo < e_s(T_0) when T_0 > SST, both the enclosure and residual
    #    checks fail loudly with UNPHYSICAL_INPUT rather than silently returning err == 0.
    from tcpyPI._batch import interval_newton_search

    env_warm_air, code_wa = prepare_sounding(
        p_deep, t_deep, r_deep, 50.0, False, False, EMANUEL_THERMO, np.empty(0), False
    )
    assert code_wa == 0
    sst_cool = 294.0  # < T_0 = 299.65 K, so e_s(T_0) > e_s(SST)
    es_cool = saturation_vapor_pressure(sst_cool, EMANUEL_THERMO)
    es_t0_wa = saturation_vapor_pressure(float(env_warm_air.T[0]), EMANUEL_THERMO)
    ev_wa = vapor_pressure(float(env_warm_air.R[0]), 101_000.0, EMANUEL_THERMO)
    assert es_t0_wa > es_cool and es_t0_wa > ev_wa
    pfl_wa = compute_p_floor(es_cool, ev_wa, env_warm_air, 0.0)
    assert pfl_wa >= 1.02 * es_t0_wa
    amb_wa = lift_parcel_prepared(
        env_warm_air.T[0], env_warm_air.R[0], env_warm_air.p[0], env_warm_air, False
    )
    ctx_wa = ColumnContext(
        sst_cool,
        es_cool,
        ev_wa,
        env_warm_air,
        amb_wa.cape,
        101_000.0,
        0.95 * es_t0_wa,
        PotentialIntensityOptions(ck_cd=2.5, p_top=50.0)._to_kernel_options(),
        EMANUEL_THERMO,
    )
    f_msl_wa, s_msl_wa = _eval_ctx_residual(101_000.0, ctx_wa)
    assert s_msl_wa.ok
    has_bad, r_bad, _ = interval_newton_search(
        0.95 * es_t0_wa,
        0.0,
        s_msl_wa,
        False,
        101_000.0,
        f_msl_wa,
        s_msl_wa,
        False,
        100_000.0,
        ctx_wa,
    )
    assert not has_bad
    assert r_bad.err == int(PotentialIntensityStatus.UNPHYSICAL_INPUT)

    # 5. High-vertical-resolution (400-level log-pressure re-gridded) sounding check (Fable R13):
    #    zeroth-order Tarski pruning across multi-level spans avoids per-level knot explosion.
    p_400 = np.geomspace(1000.0, 0.5, 400) * 100.0
    lp_src = np.log(p_deep)[::-1]
    lp_dst = np.log(p_400)
    t_400 = np.interp(lp_dst, lp_src, t_deep[::-1])
    r_400 = np.interp(lp_dst, lp_src, r_deep[::-1])

    res_400_cool = potential_intensity(
        sst=295.0,
        msl=101_000.0,
        p=p_400,
        t=t_400,
        mixing_ratio=r_400,
        options=PotentialIntensityOptions(ck_cd=0.9, p_top=50.0),
        diagnostics=True,
    )
    assert res_400_cool.ok and res_400_cool.diagnostics is not None
    assert res_400_cool.diagnostics.evaluations <= 25

    p_cap_400 = np.geomspace(1000.0, 50.0, 400) * 100.0
    lp_cap_src = np.log(p_lvls)[::-1]
    lp_cap_dst = np.log(p_cap_400)
    t_cap_400 = np.interp(lp_cap_dst, lp_cap_src, t_cap[::-1])
    r_cap_400 = np.interp(lp_cap_dst, lp_cap_src, r_cap[::-1])
    t_cap_400[0] = 299.0
    r_cap_400[0] = 0.017

    u_400_bi = potential_intensity(
        sst=305.0,
        msl=101_000.0,
        p=p_cap_400,
        t=t_cap_400,
        mixing_ratio=r_cap_400,
        options=PotentialIntensityOptions(ck_cd=5.5, p_top=5000.0, equilibrium="upper"),
        diagnostics=True,
    )
    l_400_bi = potential_intensity(
        sst=305.0,
        msl=101_000.0,
        p=p_cap_400,
        t=t_cap_400,
        mixing_ratio=r_cap_400,
        options=PotentialIntensityOptions(ck_cd=5.5, p_top=5000.0, equilibrium="lower"),
        diagnostics=True,
    )
    assert u_400_bi.ok and l_400_bi.ok
    assert u_400_bi.diagnostics is not None and l_400_bi.diagnostics is not None
    assert u_400_bi.status == PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA
    assert u_400_bi.diagnostics.multiple_equilibria is True
    assert l_400_bi.diagnostics.multiple_equilibria is True
    assert l_400_bi.diagnostics.p_rmw < 85_000.0 < 95_000.0 < u_400_bi.diagnostics.p_rmw
    assert u_400_bi.diagnostics.evaluations <= 80
