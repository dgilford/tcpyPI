"""Parity-free physics, continuity, and oracle tests for CAPE (:mod:`tcpyPI.parcel`)."""

from __future__ import annotations

import math

import numpy as np
import pytest

from fixtures import SOUNDING_FIXTURES, oracle_lift_parcel
from tcpyPI.constants import EMANUEL_THERMO, PHYSICAL_THERMO
from tcpyPI.parcel import ParcelStatus, lift_parcel
from tcpyPI.thermodynamics import (
    latent_heat,
    mixing_ratio,
    saturation_vapor_pressure,
    total_entropy,
    vapor_pressure,
)


def test_dry_parcel_in_isothermal_atmosphere_matches_exact_analytical_integral():
    """Dry parcel (r=0) in an isothermal atmosphere T_env = T0 has exact closed-form CAPE.

    With T_p(p) = T_p0 * (p / p0)^kappa and neutral buoyancy at p_lnb = p0 * (T0 / T_p0)^(1/kappa),
    piecewise-linear trapezoid integration on a fine log-p grid converges to:
        CAPE_exact = c_pd * (T_p0 - T0) - R_d * T0 * ln(p0 / p_lnb).
    """
    t0 = 250.0
    tp0 = 280.0
    p0 = 100_000.0
    kappa = EMANUEL_THERMO.rd / EMANUEL_THERMO.cpd
    p_lnb_exact = p0 * (t0 / tp0) ** (1.0 / kappa)

    p_grid = np.geomspace(p0, 10_000.0, 400)
    t_grid = np.full_like(p_grid, t0)
    r_grid = np.zeros_like(p_grid)

    res = lift_parcel(
        t_parcel=tp0,
        r_parcel=0.0,
        p_parcel=p0,
        p=p_grid,
        t=t_grid,
        mixing_ratio=r_grid,
        p_top=10_000.0,
    )
    cape_exact = EMANUEL_THERMO.cpd * (tp0 - t0) - EMANUEL_THERMO.rd * t0 * math.log(
        p0 / p_lnb_exact
    )
    assert res.status == ParcelStatus.OK
    assert math.isclose(res.cape, cape_exact, rel_tol=2e-5)
    assert math.isclose(res.p_outflow, p_lnb_exact, rel_tol=1e-4)
    assert math.isclose(res.t_outflow, t0, rel_tol=1e-14)


@pytest.mark.parametrize("name", ["example", "arabian_sea", "black_sea", "lake_victoria_2020"])
@pytest.mark.parametrize("pseudo_adiabatic", [False, True])
@pytest.mark.parametrize("thermo", [EMANUEL_THERMO, PHYSICAL_THERMO])
@pytest.mark.parametrize("pp_pa", [100_000.0, 96_250.0, 92_500.0])
def test_lift_parcel_matches_independent_brentq_oracle(name, pseudo_adiabatic, thermo, pp_pa):
    fx = SOUNDING_FIXTURES[name]
    es_sst = saturation_vapor_pressure(fx.sst, thermo)
    rp_sat = mixing_ratio(es_sst, pp_pa, thermo)

    res = lift_parcel(
        t_parcel=fx.sst,
        r_parcel=rp_sat,
        p_parcel=pp_pa,
        p=fx.p,
        t=fx.t,
        mixing_ratio=fx.r,
        pseudo_adiabatic=pseudo_adiabatic,
        thermo=thermo,
    )
    cape_ref, tob_ref, lnb_ref = oracle_lift_parcel(
        fx.sst,
        rp_sat,
        pp_pa,
        fx.p,
        fx.t,
        fx.r,
        pseudo_adiabatic=pseudo_adiabatic,
        thermo=thermo,
    )
    assert res.ok
    assert math.isclose(res.cape, cape_ref, rel_tol=1e-12, abs_tol=1e-11)
    assert math.isclose(res.t_outflow, tob_ref, rel_tol=1e-12)
    assert math.isclose(res.p_outflow, lnb_ref, rel_tol=1e-12)


@pytest.mark.parametrize("name", ["example", "arabian_sea", "black_sea"])
@pytest.mark.parametrize("level_pa", [97_500.0, 95_000.0, 92_500.0, 90_000.0])
def test_saturated_and_boundary_cape_are_smooth_to_float64_across_sounding_levels(name, level_pa):
    """Unlike v1's 0.02 J/kg noise floor, v2 CAPE shrinks linearly down to eps = 1e-4 Pa."""
    fx = SOUNDING_FIXTURES[name]
    es_sst = saturation_vapor_pressure(fx.sst)
    ev0 = vapor_pressure(fx.r[0], fx.msl)

    def _eval_both(pp: float) -> tuple[float, float]:
        c_sat = lift_parcel(
            t_parcel=fx.sst,
            r_parcel=mixing_ratio(es_sst, pp),
            p_parcel=pp,
            p=fx.p,
            t=fx.t,
            mixing_ratio=fx.r,
        ).cape
        c_bnd = lift_parcel(
            t_parcel=float(fx.t[0]),
            r_parcel=mixing_ratio(ev0, pp),
            p_parcel=pp,
            p=fx.p,
            t=fx.t,
            mixing_ratio=fx.r,
        ).cape
        return c_sat, c_bnd

    at_sat, at_bnd = _eval_both(level_pa)
    for eps_pa in (1.0, 1e-2, 1e-4):
        below_sat, below_bnd = _eval_both(level_pa + eps_pa)
        above_sat, above_bnd = _eval_both(level_pa - eps_pa)
        # Slope is ~0.5-2 J/(kg Pa), so Lipschitz bound 5.0 * eps_pa holds without a floor.
        assert abs(below_sat - above_sat) < 5.0 * eps_pa + 1e-9
        assert abs(below_sat - at_sat) < 5.0 * eps_pa + 1e-9
        assert abs(below_bnd - above_bnd) < 5.0 * eps_pa + 1e-9


@pytest.mark.parametrize("p_target_pa", [95_000.0, 92_500.0, 90_000.0])
def test_cape_is_continuous_to_float64_as_lcl_crosses_grid_level(p_target_pa):
    """Verify C^0 continuity across the unsaturated <-> saturated branch switch at p_target_pa."""
    fx = SOUNDING_FIXTURES["example"]
    tp = float(fx.t[0]) + 2.0
    pp = 100_000.0

    lo, hi = 0.010, 0.024
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        s = total_entropy(tp, mid, pp)
        ev_j = vapor_pressure(mid, p_target_pa)
        ler = math.log(ev_j / EMANUEL_THERMO.es0)
        tsat = EMANUEL_THERMO.bolton_b * ler / (EMANUEL_THERMO.bolton_a - ler) + 273.15
        s_sat = (
            (EMANUEL_THERMO.cpd + mid * EMANUEL_THERMO.cl) * math.log(tsat)
            - EMANUEL_THERMO.rd * math.log(p_target_pa - ev_j)
            + latent_heat(tsat) * mid / tsat
        )
        if s >= s_sat:
            lo = mid
        else:
            hi = mid
    rp_crit = 0.5 * (lo + hi)

    for eps_r in (1e-6, 1e-8, 1e-10):
        c_unsat = lift_parcel(
            t_parcel=tp, r_parcel=rp_crit - eps_r, p_parcel=pp, p=fx.p, t=fx.t, mixing_ratio=fx.r
        ).cape
        c_sat = lift_parcel(
            t_parcel=tp, r_parcel=rp_crit + eps_r, p_parcel=pp, p=fx.p, t=fx.t, mixing_ratio=fx.r
        ).cape
        assert abs(c_sat - c_unsat) < 2.5e6 * eps_r + 1e-9


def test_jmin_ignores_levels_strictly_below_bracketing_layer():
    fx = SOUNDING_FIXTURES["example"]
    pp = 93_000.0
    full = lift_parcel(
        t_parcel=float(fx.t[0]),
        r_parcel=float(fx.r[0]),
        p_parcel=pp,
        p=fx.p,
        t=fx.t,
        mixing_ratio=fx.r,
    )
    jmin = int(np.argmax(fx.p <= pp))
    keep = np.arange(fx.p.size) >= (jmin - 1)
    trimmed = lift_parcel(
        t_parcel=float(fx.t[0]),
        r_parcel=float(fx.r[0]),
        p_parcel=pp,
        p=fx.p[keep],
        t=fx.t[keep],
        mixing_ratio=fx.r[keep],
    )
    assert full == trimmed


def test_inclusive_ptop_and_top_truncated_status():
    fx = SOUNDING_FIXTURES["example"]
    # Cool upper levels so parcel remains strongly buoyant at ptop = 7000 Pa (70 hPa).
    t_cold = fx.t.copy()
    t_cold[fx.p <= 15_000.0] = 175.0
    keep_70 = fx.p >= 7000.0
    p_ext = np.append(fx.p[keep_70], [5000.0, 3000.0, 1000.0])
    # NaNs strictly above ptop = 7000 Pa must be ignored!
    t_ext = np.append(t_cold[keep_70], [math.nan, math.nan, math.nan])
    r_ext = np.append(fx.r[keep_70], [math.nan, math.nan, math.nan])

    es_sst = saturation_vapor_pressure(fx.sst)
    rp = mixing_ratio(es_sst, 95_000.0)

    res_ext = lift_parcel(
        t_parcel=fx.sst,
        r_parcel=rp,
        p_parcel=95_000.0,
        p=p_ext,
        t=t_ext,
        mixing_ratio=r_ext,
        p_top=7000.0,
    )
    res_base = lift_parcel(
        t_parcel=fx.sst,
        r_parcel=rp,
        p_parcel=95_000.0,
        p=fx.p[keep_70],
        t=t_cold[keep_70],
        mixing_ratio=fx.r[keep_70],
        p_top=7000.0,
    )
    assert res_ext.status == ParcelStatus.TOP_TRUNCATED
    assert res_ext.p_outflow == 7000.0
    assert res_ext == res_base


def test_bimodal_buoyancy_selects_maximum_work_candidate():
    """With a deep positive lower layer and deep negative middle barrier, pick lower LNB peak."""
    fx = SOUNDING_FIXTURES["example"]
    t_mod = fx.t.copy()
    # Warm 500-250 hPa strongly so upper crossing has less cumulative work than lower crossing.
    t_mod[(fx.p <= 50_000.0) & (fx.p >= 25_000.0)] += 25.0
    t_mod[fx.p == 20_000.0] -= 15.0  # tiny positive blip aloft, then negative above

    tp = float(fx.t[0]) + 4.0
    rp = float(fx.r[0])
    res = lift_parcel(
        t_parcel=tp, r_parcel=rp, p_parcel=100_000.0, p=fx.p, t=t_mod, mixing_ratio=fx.r
    )
    assert res.status == ParcelStatus.OK
    assert res.cape > 0.0
    assert res.p_outflow > 50_000.0


def test_ascending_and_descending_pressure_give_identical_cape():
    fx = SOUNDING_FIXTURES["example"]
    q_env = fx.r / (1.0 + fx.r)
    q_p = float(q_env[0])

    desc = lift_parcel(
        t_parcel=fx.sst,
        q_parcel=q_p,
        p_parcel=98_000.0,
        p=fx.p,
        t=fx.t,
        specific_humidity=q_env,
    )
    asc = lift_parcel(
        t_parcel=fx.sst,
        q_parcel=q_p,
        p_parcel=98_000.0,
        p=fx.p[::-1],
        t=fx.t[::-1],
        specific_humidity=q_env[::-1],
    )
    assert desc == asc


def test_stable_parcel_returns_no_buoyancy():
    fx = SOUNDING_FIXTURES["example"]
    res = lift_parcel(
        t_parcel=280.0,
        r_parcel=0.002,
        p_parcel=100_000.0,
        p=fx.p,
        t=fx.t,
        mixing_ratio=fx.r,
    )
    assert res.status == ParcelStatus.NO_BUOYANCY
    assert res.ok
    assert res.cape == 0.0
    assert math.isnan(res.t_outflow) and math.isnan(res.p_outflow)


def test_lift_parcel_specific_humidity_preserves_nan_masks():
    """Specific-humidity conversions in lift_parcel must preserve NaNs rather than turning +inf."""
    fx = SOUNDING_FIXTURES["example"]
    r = fx.r.copy()
    r[5] = np.nan
    q = r / (1.0 + r)

    res_r_rej = lift_parcel(
        t_parcel=fx.sst, r_parcel=float(fx.r[0]), p_parcel=98_000.0, p=fx.p, t=fx.t, mixing_ratio=r
    )
    res_q_rej = lift_parcel(
        t_parcel=fx.sst,
        q_parcel=float(fx.r[0] / (1.0 + fx.r[0])),
        p_parcel=98_000.0,
        p=fx.p,
        t=fx.t,
        specific_humidity=q,
    )
    assert res_r_rej.status == ParcelStatus.MISSING_DATA
    assert res_q_rej.status == ParcelStatus.MISSING_DATA

    res_r_zero = lift_parcel(
        t_parcel=fx.sst,
        r_parcel=float(fx.r[0]),
        p_parcel=98_000.0,
        p=fx.p,
        t=fx.t,
        mixing_ratio=r,
        missing_upper_humidity="zero",
    )
    res_q_zero = lift_parcel(
        t_parcel=fx.sst,
        q_parcel=float(fx.r[0] / (1.0 + fx.r[0])),
        p_parcel=98_000.0,
        p=fx.p,
        t=fx.t,
        specific_humidity=q,
        missing_upper_humidity="zero",
    )
    assert res_r_zero.status == ParcelStatus.OK
    assert res_q_zero.status == ParcelStatus.OK
    assert math.isclose(res_r_zero.cape, res_q_zero.cape, rel_tol=1e-13)

    # Parcel q_parcel=NaN must also report MISSING_DATA, not UNPHYSICAL_INPUT.
    res_qp_nan = lift_parcel(
        t_parcel=fx.sst,
        q_parcel=math.nan,
        p_parcel=98_000.0,
        p=fx.p,
        t=fx.t,
        specific_humidity=fx.r / (1.0 + fx.r),
    )
    assert res_qp_nan.status == ParcelStatus.MISSING_DATA

    # hPa parcel launch pressure must name 'p_parcel' and 'lift_parcel()' in ValueError.
    with pytest.raises(ValueError, match=r"'p_parcel'.*lift_parcel\(\)"):
        lift_parcel(
            t_parcel=fx.sst,
            r_parcel=float(fx.r[0]),
            p_parcel=1000.0,
            p=fx.p,
            t=fx.t,
            mixing_ratio=fx.r,
        )


def test_supersaturated_launch_matches_brentq_oracle_and_rejects_unphysical_launch():
    """Mild supersaturation (1.15 * e_s) matches brentq launch; extreme launch fails."""
    fx = SOUNDING_FIXTURES["example"]
    tp = 301.15
    pp = 100_000.0
    es_tp = saturation_vapor_pressure(tp, EMANUEL_THERMO)
    rp_mild = mixing_ratio(1.15 * es_tp, pp, EMANUEL_THERMO)
    qp_mild = rp_mild / (1.0 + rp_mild)

    for pseudo in (False, True):
        res_r = lift_parcel(
            t_parcel=tp,
            r_parcel=rp_mild,
            p_parcel=pp,
            p=fx.p,
            t=fx.t,
            mixing_ratio=fx.r,
            pseudo_adiabatic=pseudo,
        )
        res_q = lift_parcel(
            t_parcel=tp,
            q_parcel=qp_mild,
            p_parcel=pp,
            p=fx.p,
            t=fx.t,
            specific_humidity=fx.r / (1.0 + fx.r),
            pseudo_adiabatic=pseudo,
        )
        o_cape, o_tob, o_lnb = oracle_lift_parcel(
            tp, rp_mild, pp, fx.p, fx.t, fx.r, pseudo_adiabatic=pseudo
        )
        assert res_r.status == ParcelStatus.OK
        assert res_q.status == ParcelStatus.OK
        assert math.isclose(res_r.cape, o_cape, rel_tol=1e-12)
        assert math.isclose(res_q.cape, o_cape, rel_tol=1e-12)
        assert math.isclose(res_r.t_outflow, o_tob, rel_tol=1e-12)
        assert math.isclose(res_r.p_outflow, o_lnb, rel_tol=1e-12)
        if not pseudo:
            assert math.isclose(res_r.cape, 6213.140634, abs_tol=1e-5)

    # Extreme launch humidities (q_parcel=0.6 -> r=1.5, r_parcel=0.5, q_parcel=0.5/1.5) must
    # return ParcelStatus.UNPHYSICAL_INPUT for both humidity spellings!
    for bad_kw in (
        {"q_parcel": 0.6},
        {"r_parcel": 0.5},
        {"q_parcel": 0.5 / 1.5},
    ):
        res_bad = lift_parcel(
            t_parcel=tp,
            p_parcel=pp,
            p=fx.p,
            t=fx.t,
            mixing_ratio=fx.r,
            **bad_kw,
        )
        assert res_bad.status == ParcelStatus.UNPHYSICAL_INPUT
        assert math.isnan(res_bad.cape)
        assert math.isnan(res_bad.t_outflow) and math.isnan(res_bad.p_outflow)


@pytest.mark.parametrize("pseudo", [False, True])
@pytest.mark.parametrize("level", [7_000.0, 10_000.0, 15_000.0, 25_000.0])
def test_supersaturated_launch_cape_is_continuous_across_a_sounding_level(level, pseudo):
    """The launch state must join the level steps as the launch pressure crosses a level.

    Below a few times ``e_v`` a supersaturated launch equilibrates on the unsaturated branch;
    deciding it by ``e_v > e_s(T)`` alone made CAPE jump by up to 59 J/kg at these levels.
    """
    fx = SOUNDING_FIXTURES["example"]
    assert level in fx.p
    tp = 300.0
    e_v = 1.04 * saturation_vapor_pressure(tp, EMANUEL_THERMO)
    capes = []
    for pp in (level * (1.0 - 1e-10), level, level * (1.0 + 1e-10)):
        res = lift_parcel(
            t_parcel=tp,
            r_parcel=mixing_ratio(e_v, pp, EMANUEL_THERMO),
            p_parcel=pp,
            p=fx.p,
            t=fx.t,
            mixing_ratio=fx.r,
            pseudo_adiabatic=pseudo,
        )
        assert res.status == ParcelStatus.TOP_TRUNCATED
        capes.append(res.cape)
        o_cape, _, _ = oracle_lift_parcel(
            tp, mixing_ratio(e_v, pp, EMANUEL_THERMO), pp, fx.p, fx.t, fx.r, pseudo_adiabatic=pseudo
        )
        assert math.isclose(res.cape, o_cape, rel_tol=1e-11)
    assert max(capes) - min(capes) < 1e-4


@pytest.mark.filterwarnings("error")
def test_lift_parcel_treats_masked_entries_as_missing():
    """Masked parcel scalars and sounding entries behave like ``NaN`` and raise no warning."""
    fx = SOUNDING_FIXTURES["example"]
    parcel = {"t_parcel": fx.t[0], "r_parcel": fx.r[0], "p_parcel": fx.p[0]}
    sounding = {"p": fx.p, "t": fx.t, "mixing_ratio": fx.r}
    t_masked = np.ma.array(fx.t, copy=True)
    t_masked[3] = np.ma.masked
    cases = [
        ({**parcel, "t_parcel": np.ma.array(fx.t[0], mask=True)}, {**parcel, "t_parcel": np.nan}),
        ({**sounding, "t": t_masked}, {**sounding, "t": np.ma.filled(t_masked, np.nan)}),
    ]
    for masked, filled in cases:
        res_masked = lift_parcel(**{**parcel, **sounding, **masked})
        res_filled = lift_parcel(**{**parcel, **sounding, **filled})
        assert res_masked.status == res_filled.status != ParcelStatus.OK
