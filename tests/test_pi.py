"""Parity-free tests for :func:`tcpyPI.potential_intensity`, its statuses and solver internals."""

from __future__ import annotations

import inspect
import json
import math
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from itertools import pairwise
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import brentq

from fixtures import (
    SOUNDING_FIXTURES,
    SoundingFixture,
    buoyancy_profile_sounding,
    capped_bistable_sounding,
    corpus_sounding,
    deep_stratosphere_sounding,
    oracle_potential_intensity,
    solve_all_fixtures,
)
from tcpyPI import (
    EMANUEL_THERMO,
    PHYSICAL_THERMO,
    PotentialIntensityOptions,
    SolverTier,
    potential_intensity,
)
from tcpyPI import PotentialIntensityStatus as Status
from tcpyPI._bounds import (
    exact_g_interval_bounds,
    fast_g_lower_bound,
    g_lower_bound_without_ascent,
    g_slope_bounds,
    g_slope_bounds_by_outflow,
    launch_pressure_cap,
    needs_full_cape_bounds,
)
from tcpyPI._column import (
    _DISTINCT_ROOT_SEP_PA,
    RmwState,
    _classify_equilibrium_status,
    _eval_ctx_residual,
    _has_outflow_jump,
    evaluate_rmw_state,
    make_column_context,
    predict_root,
    pressure_drop,
)
from tcpyPI._equilibria import (
    _outflow_switch_sides,
    highest_equilibrium,
    is_only_equilibrium,
    lowest_equilibrium,
)
from tcpyPI._numba import NUMBA_DISABLED
from tcpyPI._parcel_bounds import (
    _dry_adiabat_is_coldest,
    _make_launch,
    _make_parcel,
    _step,
    fast_cape_upper_and_tout_min,
    parcel_cape_and_tout_bounds,
)
from tcpyPI.parcel import lift_parcel_prepared, prepare_sounding
from tcpyPI.status import PARCEL_NO_BUOYANCY, PARCEL_OK, PARCEL_TOP_TRUNCATED
from tcpyPI.thermodynamics import mixing_ratio, saturation_vapor_pressure

REPO_ROOT = Path(__file__).resolve().parent.parent
EXAMPLE = SOUNDING_FIXTURES["example"]
FRANCINE = SOUNDING_FIXTURES["francine_issue77"]
DEEP = deep_stratosphere_sounding()  # SST unset: every use supplies one
CAPPED = capped_bistable_sounding()
MULTI = (Status.OK_MULTIPLE_EQUILIBRIA,)
TOP = (Status.OK_TOP_TRUNCATED,)
C1_OPTIONS = {"pseudo_adiabatic": True, "p_top": 50.0}


def _with(arr, index, value):
    """Return a copy of ``arr`` with ``arr[index] = value``."""
    out = arr.copy()
    out[index] = value
    return out


def _levels(fx, selection):
    """Return ``fx`` restricted to the selected levels."""
    return fx._replace(p=fx.p[selection], t=fx.t[selection], r=fx.r[selection])


def _level(fx, p_pa):
    """Return the index of the level at exactly ``p_pa``."""
    return int(np.where(fx.p == p_pa)[0][0])


def _pi(fx, *, specific_humidity=None, diagnostics=False, thermo=EMANUEL_THERMO, **options):
    """Solve a fixture (optionally via ``specific_humidity``); other keywords are option fields."""
    column = {"sst": fx.sst, "msl": fx.msl, "p": fx.p, "t": fx.t, "thermo": thermo}
    if specific_humidity is None:
        column["mixing_ratio"] = fx.r
    else:
        column["specific_humidity"] = specific_humidity
    opts = PotentialIntensityOptions(**options)
    return potential_intensity(**column, options=opts, diagnostics=diagnostics)


def _solve(fx, **kwargs):
    """:func:`_pi` with diagnostics, which are asserted to be present."""
    res = _pi(fx, diagnostics=True, **kwargs)
    assert res.diagnostics is not None
    return res


def _pair(fx, **options):
    """Solve for the ``"upper"`` and the ``"lower"`` equilibrium (with diagnostics)."""
    return _solve(fx, equilibrium="upper", **options), _solve(fx, equilibrium="lower", **options)


def _check_pair(fx, options, statuses, targets, abs_tol=0.0):
    """Solve both equilibria; check each one's status, multi flag, residual and ``p_rmw`` target.

    A ``(lo, hi)`` target brackets the root for the independent brentq oracle, which ``p_rmw``,
    ``vmax`` and ``pmin`` must match to 1e-10; a float target pins ``p_rmw`` within ``abs_tol``.
    Returns ``(upper, lower, oracle_results)``.
    """
    pair = _pair(fx, **options)
    refs = []
    cases = zip(("upper", "lower"), pair, statuses, targets, strict=True)
    for which, res, allowed, target in cases:
        assert allowed is None or res.status in allowed, which
        assert res.diagnostics.multiple_equilibria is True, which
        assert abs(res.diagnostics.residual) <= 1e-8, which
        if isinstance(target, tuple):
            ref = oracle_potential_intensity(fx, bracket=target, **options)
            assert math.isclose(res.diagnostics.p_rmw, ref[4], rel_tol=1e-10), which
            assert math.isclose(res.vmax, ref[0], rel_tol=1e-10), which
            assert math.isclose(res.pmin, ref[1], rel_tol=1e-10), which
            refs.append(ref)
        elif target is not None:
            assert math.isclose(res.diagnostics.p_rmw, target, abs_tol=abs_tol), which
    return (*pair, refs)


def _column_context(fx, **options):
    """Build the solver's standard per-column context for a fixture."""
    opts = PotentialIntensityOptions(**options)._to_kernel_options()
    env, code = prepare_sounding(
        fx.p, fx.t, fx.r, opts.p_top, False, False, EMANUEL_THERMO, np.empty(0), False
    )
    assert code == 0
    ctx, status = make_column_context(fx.sst, fx.msl, env, opts, EMANUEL_THERMO)
    assert status == 0
    return ctx


def _candidate(fx, **options):
    """Column context, surface residual and state, and the predictor's candidate equilibrium."""
    ctx = _column_context(fx, **options)
    f_msl, state_msl = _eval_ctx_residual(ctx.p_msl, ctx)
    assert state_msl.ok
    cand, _ = predict_root(f_msl, state_msl, ctx)
    return ctx, f_msl, state_msl, cand


def _g_secant_slopes(ctx, a, b, n):
    """Secant slopes of ``G`` between ``n`` evenly spaced points of ``[a, b]``."""
    xs = np.linspace(a, b, n)
    gs = np.array([_eval_ctx_residual(float(x), ctx)[0] + float(x) for x in xs])
    return np.diff(gs) / np.diff(xs)


def _run_python(code: str, env: dict[str, str]) -> str:
    """Run ``code`` in a fresh interpreter and return its stripped stdout."""
    proc = subprocess.run(
        [sys.executable, "-c", code], env=env, check=True, capture_output=True, text=True
    )
    return proc.stdout.strip()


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
    opts = {"pseudo_adiabatic": pseudo_adiabatic, "dissipative_heating": dissipative_heating}
    res = _solve(fx, thermo=thermo, **opts)
    ref = oracle_potential_intensity(fx, thermo=thermo, **opts)
    vmax_ref, pmin_ref, to_ref, lnb_ref, prmw_ref = ref

    assert res.ok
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
    batch = fx._replace(
        sst=fx.sst + rng.uniform(-0.5, 0.5, n),
        msl=fx.msl + rng.uniform(-500.0, 500.0, n),
        t=fx.t[None, :] + rng.uniform(-0.5, 0.5, (n, fx.p.size)),
        r=fx.r[None, :] * rng.uniform(0.8, 1.2, (n, fx.p.size)),
    )
    res = _solve(batch)
    assert np.all(res.status == int(Status.OK))
    assert np.all(np.isfinite(res.vmax))
    assert np.max(np.abs(res.diagnostics.residual)) <= 1e-7


def test_choice_a1_cold_sst_continuity_vs_optional_sst_min_mask():
    """Choice A1: SST <= 5 degC is computed smoothly by default; sst_min=278.15 sets COLD_SST."""
    fx = SOUNDING_FIXTURES["subpolar_55s"]
    sst_sweep = np.array([279.15, 278.20, 278.15, 278.10, 276.15])  # crosses 5.0 C = 278.15 K
    cold = fx._replace(sst=sst_sweep, t=fx.t - 4.0, r=fx.r * 0.6)
    res_default = _pi(cold)
    assert np.all(res_default.status == int(Status.OK))
    assert np.all(res_default.vmax > 0.0)
    assert abs(res_default.vmax[1] - res_default.vmax[3]) < 1.0  # no 34 m/s -> NaN cliff

    res_masked = _pi(cold, sst_min=278.15)
    assert list(res_masked.status) == [int(Status.OK)] * 2 + [int(Status.COLD_SST)] * 3
    assert np.all(np.isnan(res_masked.vmax[2:]))


def test_choice_b1_elevated_lowest_pressure_clamps_to_p_lowest():
    """Choice B1: with 850 hPa as lowest valid level, the launch clamps to min(p_rmw, 850 hPa)."""
    elevated = _levels(EXAMPLE, EXAMPLE.p <= 85_000.0)._replace(sst=296.0, msl=88_000.0)
    res = _solve(elevated)
    assert res.ok
    assert res.vmax >= 0.0 and math.isfinite(res.pmin)


def test_p_rmw_min_bounds_the_equilibrium_of_the_capped_launch_zone():
    """Above the lowest level ``G`` is constant; its root counts only at or above the floor."""
    elevated = _levels(EXAMPLE, EXAMPLE.p <= 85_000.0)
    root = _solve(elevated).diagnostics.p_rmw
    assert 85_000.0 < root < elevated.msl
    kept = _solve(elevated, p_rmw_min=root - 1.0)
    assert kept.status == Status.OK and kept.diagnostics.p_rmw == root
    for floor in (root + 1.0, 95_000.0, elevated.msl + 1.0):
        res = _solve(elevated, p_rmw_min=floor)
        assert res.status == Status.HYPERCANE_NO_EQUILIBRIUM, floor
        assert math.isnan(res.vmax) and math.isnan(res.diagnostics.p_rmw), floor


@pytest.mark.parametrize("equilibrium", ["upper", "lower"])
def test_equilibrium_just_above_p_rmw_min_is_found(equilibrium):
    """The sweeps treat the last stretch above the floor like any other cell."""
    cp = SOUNDING_FIXTURES["central_pacific_1989"]
    fx = _levels(cp, slice(2, None))._replace(sst=cp.sst + 3.0)
    options = {"ck_cd": 0.76759366, "equilibrium": equilibrium}
    root = _solve(fx, **options).diagnostics.p_rmw
    assert math.isclose(root, 94_999.99998409, abs_tol=1e-7)
    for below in (6e-5, 1e-6):
        res = _solve(fx, p_rmw_min=root - below, **options)
        assert res.status == Status.OK, below
        assert math.isclose(res.diagnostics.p_rmw, root, abs_tol=1e-8), below
        ref = oracle_potential_intensity(fx, ck_cd=0.76759366, bracket=(root - below, 95_000.0))
        assert math.isclose(res.vmax, ref[0], rel_tol=1e-10), below
    assert _solve(fx, p_rmw_min=root + 1e-6, **options).status == Status.HYPERCANE_NO_EQUILIBRIUM


@pytest.mark.parametrize("equilibrium", ["upper", "lower"])
@pytest.mark.parametrize(
    "case",
    [
        "example",
        "central_pacific_1989",
        "corpus:era5_classic_deep_tropics_2013",
        "corpus:era5_multiroot_coral_sea_mar_2020",
        "corpus:era5_multiroot_philippine_sea_oct_2013",
        "corpus:era5_multiroot_mozambique_channel_aug_2020",
        "corpus:era5_multiroot_arabian_sea_2020",
    ],
)
def test_returned_p_rmw_as_floor_returns_the_same_equilibrium(case, equilibrium):
    """``p_rmw`` is the end of the root bracket with ``F >= 0``, and the floor is in the domain."""
    name = case.removeprefix("corpus:")
    fx = corpus_sounding(name) if case.startswith("corpus:") else SOUNDING_FIXTURES[name]
    first = _solve(fx, equilibrium=equilibrium)
    assert first.ok
    root = float(first.diagnostics.p_rmw)
    again = _solve(fx, equilibrium=equilibrium, p_rmw_min=root)
    assert again.ok, again.status
    assert abs(float(again.diagnostics.p_rmw) - root) <= 1e-8
    assert math.isclose(again.vmax, first.vmax, rel_tol=1e-10)
    if equilibrium == "lower":  # whatever lies above the floor is still there
        assert again.status == first.status
        assert again.diagnostics.multiple_equilibria == first.diagnostics.multiple_equilibria
    else:  # nothing lies above the upper equilibrium
        assert not again.diagnostics.multiple_equilibria
    # An equilibrium below the floor by more than the root tolerance is outside the domain.
    above = _solve(fx, equilibrium=equilibrium, p_rmw_min=root + 1e-6)
    assert not math.isclose(float(above.diagnostics.p_rmw), root, abs_tol=1e-3)


def test_returned_p_rmw_as_floor_returns_the_same_outflow_jump():
    """At a jump ``p_rmw`` is the end with ``F > 0`` even when the other end is reported."""
    # fmt: off
    t = np.array([
        295.0, 302.77389849, 296.47919845, 300.35655633, 305.78463337,
        301.48077333, 297.17705384, 300.83506704, 305.48841361,
    ])
    # fmt: on
    p = 96_000.0 * np.exp(-0.0075 * np.arange(-1, 8))
    fx = SoundingFixture("outflow_jump", 300.0, 96_020.0, p, t, _with(np.full(9, 0.008), 3, 0.018))
    for equilibrium in ("upper", "lower"):
        first = _solve(fx, ck_cd=2.786, equilibrium=equilibrium)
        assert first.status == Status.OK_OUTFLOW_AMBIGUOUS
        assert first.diagnostics.residual < 0.0  # the state reported is the one above the jump
        root = float(first.diagnostics.p_rmw)
        again = _solve(fx, ck_cd=2.786, equilibrium=equilibrium, p_rmw_min=root)
        assert again.status == Status.OK_OUTFLOW_AMBIGUOUS
        assert abs(float(again.diagnostics.p_rmw) - root) <= 1e-8
        assert math.isclose(again.vmax, first.vmax, rel_tol=1e-10)
        assert math.isclose(again.diagnostics.residual, first.diagnostics.residual, rel_tol=1e-6)


def test_choice_c1_hypercane_turnover_and_narrow_hump():
    """Choice C1: a deep atmosphere reports hypercane turnover and resolves near-critical humps."""
    # Supercritical hypercane (48 C SST, pseudo-adiabatic): F(p) < 0 down to the floor.
    hyper = _pi(DEEP._replace(sst=48.0 + 273.15), **C1_OPTIONS)
    assert hyper.status == Status.HYPERCANE_NO_EQUILIBRIUM
    assert math.isnan(hyper.vmax) and math.isnan(hyper.pmin)

    # Near-critical reversible storm (40 C SST, ck_cd=1.5): a narrow +2.9 hPa hump around 233 hPa,
    # well below v1's 400 hPa bailout, must converge.
    warm = DEEP._replace(sst=40.0 + 273.15)
    options = {"ck_cd": 1.5, "pseudo_adiabatic": False, "p_top": 50.0}
    near_crit = _solve(warm, **options)
    assert near_crit.ok
    assert near_crit.diagnostics.p_rmw < 40_000.0
    assert abs(near_crit.diagnostics.residual) <= 1e-7

    # F crosses zero twice there (a stable hurricane root above an unstable hypercane-branch
    # root); the solver must return the highest-pressure one.
    ctx = _column_context(warm, **options)
    column = (ctx.sst, ctx.es_sst, ctx.ev_surface, ctx.env, ctx.opts, EMANUEL_THERMO)

    def residual(p: float) -> float:
        state = evaluate_rmw_state(p, *column)
        return pressure_drop(state, ctx.cape_ambient, ctx.p_msl, 1.5, EMANUEL_THERMO.rd, 0.5) - p

    p_scan = np.linspace(8_000.0, 35_000.0, 120)
    f_scan = np.array([residual(float(pv)) for pv in p_scan])
    sign_flips = np.where(np.signbit(f_scan[:-1]) != np.signbit(f_scan[1:]))[0]
    assert sign_flips.size == 2
    brackets = [(float(p_scan[idx]), float(p_scan[idx + 1])) for idx in sign_flips]
    roots = [brentq(residual, lo, hi, xtol=1e-10) for lo, hi in brackets]
    assert math.isclose(near_crit.diagnostics.p_rmw, max(roots), rel_tol=1e-11)

    # A negative local peak (~35,770 Pa) must not stop the search short of the top-truncated
    # equilibrium at lower pressure.
    past_dip = _solve(DEEP._replace(sst=306.7), ck_cd=1.5, pseudo_adiabatic=True, p_top=100.0)
    assert past_dip.status == Status.OK_TOP_TRUNCATED
    assert math.isclose(past_dip.diagnostics.p_rmw, 30_564.52628, rel_tol=1e-7)
    assert abs(past_dip.diagnostics.residual) <= 1e-8

    # Evaluation budget of the march through the isothermal stratosphere.
    budget = _solve(DEEP._replace(sst=309.0), ck_cd=1.04, **C1_OPTIONS)
    assert int(budget.diagnostics.evaluations) <= 120


def test_choice_c1_narrow_hump_pair_with_top_truncated_lower_root():
    """Choice C1: a narrow positive hump between two negative march samples hides no root.

    Both roots match the oracle; the lower one's plume is cut at ``p_top``, and OK_TOP_TRUNCATED
    outranks OK_MULTIPLE_EQUILIBRIA while ``multiple_equilibria`` stays set.
    """
    fx, options = DEEP._replace(sst=310.0), {"ck_cd": 1.033, **C1_OPTIONS}
    targets = ((34_650.0, 34_850.0), (31_350.0, 31_550.0))
    upper, lower, (ref_upper, ref_lower) = _check_pair(fx, options, (MULTI, TOP), targets)
    assert math.isclose(upper.p_outflow, ref_upper[3], rel_tol=1e-10)
    assert lower.p_outflow == ref_lower[3] == 50.0


# (sst, ck_cd, upper status, (upper, lower) p_rmw target); the lower root is always top-truncated.
C1_PAIRS = [
    (310.25, 1.008, MULTI, (34_829.928, 32_181.819)),  # second narrow hump
    (303.0, 3.2665, TOP, ((11_000.0, 11_500.0), (10_429.0, 10_430.0))),  # same-outflow swallowtail
    # ~97 Pa arch below the 100 hPa boundary-LCL kink at 10,440.52 Pa
    (303.0, 3.2669, TOP, ((11_000.0, 11_500.0), (10_300.0, 10_375.0))),
    # bistable across a > 0.70 log-pressure outflow shift in the isothermal stratosphere
    (309.5, 1.084, MULTI, ((36_800.0, 37_050.0), (30_400.0, 30_650.0))),
    (308.0, 1.260, MULTI, ((41_300.0, 41_500.0), (28_150.0, 28_350.0))),
]


@pytest.mark.parametrize(
    "sst, ck_cd, upper_status, targets", C1_PAIRS, ids=[f"sst{c[0]}-ck{c[1]}" for c in C1_PAIRS]
)
def test_choice_c1_multi_root_pairs(sst, ck_cd, upper_status, targets):
    """Choice C1: both roots of each deep-sounding multi-root case are isolated."""
    options = {"ck_cd": ck_cd, **C1_OPTIONS}
    _check_pair(DEEP._replace(sst=sst), options, (upper_status, TOP), targets, abs_tol=1e-2)


def test_choice_d1_missing_humidity_reject_default_vs_zero_override():
    """Choice D1: missing upper humidity is rejected unless zeroed; the surface value is required.

    Specific humidity must carry NaNs through its conversion exactly like mixing ratio.
    """
    zero = {"missing_upper_humidity": "zero"}
    upper_nan = EXAMPLE._replace(r=_with(EXAMPLE.r, 12, np.nan))
    res_reject = _pi(upper_nan)
    assert res_reject.status == Status.MISSING_HUMIDITY
    assert math.isnan(res_reject.vmax)
    res_zero = _pi(upper_nan, **zero)
    assert res_zero.status == Status.OK
    assert math.isfinite(res_zero.vmax)

    sfc_nan = EXAMPLE._replace(r=_with(EXAMPLE.r, 0, np.nan))
    assert _pi(sfc_nan, **zero).status == Status.MISSING_SURFACE_HUMIDITY
    q_sfc_nan = sfc_nan.r / (1.0 + sfc_nan.r)
    res_q_sfc = _pi(sfc_nan, specific_humidity=q_sfc_nan, **zero)
    assert res_q_sfc.status == Status.MISSING_SURFACE_HUMIDITY

    r5_nan = EXAMPLE._replace(r=_with(EXAMPLE.r, 5, np.nan))
    q5_nan = r5_nan.r / (1.0 + r5_nan.r)
    assert _pi(r5_nan, specific_humidity=q5_nan).status == Status.MISSING_HUMIDITY
    q5_zero = _pi(r5_nan, specific_humidity=q5_nan, **zero)
    assert q5_zero.status == Status.OK
    assert math.isclose(q5_zero.vmax, _pi(r5_nan, **zero).vmax, rel_tol=1e-13)


def test_full_pi_status_waterfall_and_postconditions():
    """Zero-PI and top-truncated statuses with their finite/NaN postconditions."""
    # ZERO_NO_BUOYANCY: SST cold enough that the saturated parcel has zero CAPE.
    z_nb = _pi(EXAMPLE._replace(sst=275.0))
    assert z_nb.status == Status.ZERO_NO_BUOYANCY
    assert z_nb.vmax == 0.0 and math.isfinite(z_nb.pmin)
    assert math.isnan(z_nb.t_outflow) and math.isnan(z_nb.p_outflow)

    # ZERO_SUBCRITICAL: 0 < CAPE* <= CAPE_boundary (SST slightly below a warm moist BL).
    z_sub = _pi(EXAMPLE._replace(sst=299.0, r=_with(EXAMPLE.r, 0, 0.0235)))
    assert z_sub.status == Status.ZERO_SUBCRITICAL
    assert z_sub.vmax == 0.0 and math.isfinite(z_sub.pmin)
    assert math.isfinite(z_sub.t_outflow) and math.isfinite(z_sub.p_outflow)

    # OK_TOP_TRUNCATED: p_top = 200 hPa cuts the warm tropical plume while still buoyant.
    trunc = _pi(EXAMPLE, p_top=20_000.0)
    assert trunc.status == Status.OK_TOP_TRUNCATED
    assert trunc.vmax > 0.0 and trunc.p_outflow == 20_000.0


@pytest.mark.parametrize(
    "changes, status",
    [
        ({"sst": np.nan}, Status.MISSING_SST),
        ({"msl": np.nan}, Status.MISSING_PRESSURE),
        ({"p": _with(EXAMPLE.p, 3, np.nan)}, Status.MISSING_PRESSURE),
        ({"t": _with(EXAMPLE.t, 4, np.nan)}, Status.MISSING_TEMPERATURE),
        ({"sst": 390.0}, Status.UNPHYSICAL_INPUT),
    ],
    ids=["nan-sst", "nan-msl", "nan-pressure-level", "nan-temperature-level", "sst-390K"],
)
def test_status_waterfall_missing_and_unphysical_inputs(changes, status):
    assert _pi(EXAMPLE._replace(**changes)).status == status


@pytest.mark.parametrize(
    "field, index, status",
    [
        ("sst", (), Status.MISSING_SST),
        ("msl", (), Status.MISSING_PRESSURE),
        ("t", 0, Status.MISSING_TEMPERATURE),
        ("r", 0, Status.MISSING_SURFACE_HUMIDITY),
        ("r", 5, Status.MISSING_HUMIDITY),
    ],
)
def test_masked_array_entries_are_missing_values(field, index, status):
    """A masked ``numpy.ma`` entry is treated like ``NaN``, not as the value stored under it."""
    values = np.ma.array(getattr(EXAMPLE, field), dtype=np.float64, copy=True)
    values[index] = np.ma.masked
    masked = _pi(EXAMPLE._replace(**{field: values}))
    filled = _pi(EXAMPLE._replace(**{field: np.ma.filled(values, np.nan)}))
    assert masked.status == filled.status == status
    assert math.isnan(masked.vmax)


def test_subsurface_nans_skip_fixes_surface_launch_level():
    fx = EXAMPLE
    sub = fx._replace(t=_with(fx.t, slice(2), np.nan), r=_with(fx.r, slice(2), np.nan))
    assert _pi(sub).status == Status.MISSING_TEMPERATURE

    skipped = _pi(sub, subsurface_nans="skip")
    trimmed = _pi(_levels(fx, slice(2, None)))
    assert skipped.status == Status.OK
    assert math.isclose(skipped.vmax, trimmed.vmax, rel_tol=1e-14)
    assert math.isclose(skipped.pmin, trimmed.pmin, rel_tol=1e-14)


@pytest.mark.parametrize("heating", [True, False])
def test_pi_diagnostics_match_standalone_calculations(heating):
    from tcpyPI import disequilibrium, efficiency, log_decomposition

    fx = EXAMPLE
    settings = dict(ck_cd=0.8, dissipative_heating=heating)
    for sst in (fx.sst, np.array([fx.sst, np.nan])):
        result = potential_intensity(
            sst=sst,
            msl=fx.msl,
            p=fx.p,
            t=fx.t,
            mixing_ratio=fx.r,
            options=PotentialIntensityOptions(**settings),
            diagnostics=True,
        )
        diag = result.diagnostics
        args = result.vmax, sst, result.t_outflow
        expected = log_decomposition(*args, **settings)
        np.testing.assert_equal(
            diag.efficiency, efficiency(sst, result.t_outflow, dissipative_heating=heating)
        )
        np.testing.assert_equal(diag.disequilibrium, disequilibrium(*args, **settings))
        for field in ("ln_vmax2", "ln_eff", "ln_diseq", "ln_ck_cd"):
            np.testing.assert_equal(getattr(diag, field), getattr(expected, field))


def test_shared_vs_2d_pressure_ascending_and_parallel_modes_are_bit_identical():
    fx = FRANCINE
    n = 150
    cols = {"sst": np.linspace(298.0, 304.0, n), "msl": np.linspace(100_500.0, 101_800.0, n)}
    t = np.broadcast_to(fx.t, (n, fx.p.size)).copy()
    q = np.broadcast_to(fx.r / (1.0 + fx.r), (n, fx.p.size)).copy()
    p_2d = np.broadcast_to(fx.p, (n, fx.p.size)).copy()
    ascending = {"t": t[:, ::-1], "specific_humidity": q[:, ::-1]}

    reference = potential_intensity(**cols, p=fx.p, t=t, specific_humidity=q, parallel=True)
    others = {
        "serial": potential_intensity(**cols, p=fx.p, t=t, specific_humidity=q, parallel=False),
        "ascending": potential_intensity(**cols, p=fx.p[::-1], **ascending, parallel=True),
        "2d-ascending": potential_intensity(**cols, p=p_2d[:, ::-1], **ascending),
    }
    for mode, other in others.items():
        for field in ("vmax", "pmin", "t_outflow", "p_outflow", "status"):
            np.testing.assert_array_equal(
                getattr(reference, field), getattr(other, field), err_msg=f"{mode}: {field}"
            )


def test_threadpool_concurrent_nogil_execution():
    sst_chunk = np.linspace(297.0, 304.0, 80)

    def _worker(offset: float) -> np.ndarray:
        fx = EXAMPLE
        out = potential_intensity(
            sst=sst_chunk + offset, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r, parallel="auto"
        )
        return out.vmax

    offsets = [0.0, 0.1, -0.1, 0.2, -0.2, 0.3, -0.3, 0.4]
    expected = [_worker(off) for off in offsets]
    with ThreadPoolExecutor(max_workers=8) as pool:
        actual = list(pool.map(_worker, offsets))
    for exp, act in zip(expected, actual, strict=True):
        np.testing.assert_array_equal(exp, act)


@pytest.mark.parametrize(
    "changes, match",
    [
        ({"sst": 29.0}, "Celsius"),
        ({"t": EXAMPLE.t - 273.15}, "Celsius"),
        ({"msl": 1010.0}, "hPa"),
        ({"p": EXAMPLE.p / 100.0}, "hPa"),
        ({"r": EXAMPLE.r * 1000.0}, "g/kg"),
        ({"p": _with(EXAMPLE.p, [2, 3], EXAMPLE.p[[3, 2]])}, "monotonic"),
    ],
    ids=["sst-celsius", "t-celsius", "msl-hpa", "p-hpa", "humidity-g-per-kg", "p-non-monotonic"],
)
def test_unit_plausibility_errors(changes, match):
    with pytest.raises(ValueError, match=match):
        _pi(EXAMPLE._replace(**changes))


def test_schema_and_option_validation_errors():
    fx = EXAMPLE
    # Exactly one humidity variable is required.
    with pytest.raises(ValueError, match="exactly one"):
        potential_intensity(sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t)
    with pytest.raises(ValueError, match="exactly one"):
        potential_intensity(
            sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r, specific_humidity=fx.r
        )
    for field, bad_value in (("ck_cd", 0.0), ("wind_reduction", 0.0), ("equilibrium", "middle")):
        with pytest.raises(ValueError, match=field):
            PotentialIntensityOptions(**{field: bad_value})


def test_per_column_mixed_vertical_ordering_is_neighbor_independent():
    """Mixed descending and ascending per-column pressure profiles resolve independently."""
    fx = EXAMPLE
    p, t, r = (np.stack([x, x[::-1]], axis=0) for x in (fx.p, fx.t, fx.r))
    sst, msl = np.array([fx.sst, fx.sst]), np.array([fx.msl, fx.msl])
    batch = _solve(SoundingFixture("mixed_ordering", sst, msl, p, t, r))
    single = _solve(fx)
    assert list(batch.status) == [int(Status.OK)] * 2
    np.testing.assert_allclose(batch.vmax, [single.vmax, single.vmax], rtol=0.0, atol=0.0)
    np.testing.assert_allclose(batch.pmin, [single.pmin, single.pmin], rtol=0.0, atol=0.0)


def test_merra2_polar_zero_pi_outflow_jumps():
    """Real MERRA-2 cold polar soundings where rat jumps while vmax == 0 return zero-PI."""
    sample_path = REPO_ROOT / "data" / "sample_data.nc"
    if not sample_path.exists():
        pytest.skip("data/sample_data.nc not present.")
    xr = pytest.importorskip("xarray")
    with xr.open_dataset(sample_path) as ds:
        p_pa = ds["p"].values * 100.0
        for m_idx, lat_idx, lon_idx, d_sst in [(5, 61, 74, -2.65), (1, 64, 29, -2.35)]:
            col = ds.isel(month=m_idx, lat=lat_idx, lon=lon_idx)
            sst = float(col["sst"].values) + 273.15 + d_sst
            msl = float(col["msl"].values) * 100.0
            t, r = col["t"].values + 273.15, col["q"].values * 1e-3
            fx = SoundingFixture("merra2_polar", sst, msl, p_pa, t, r)
            out = _solve(fx, missing_upper_humidity="zero")
            assert out.ok
            assert out.vmax == 0.0
            assert math.isfinite(out.pmin)
            assert abs(out.diagnostics.residual) > 1e-2


def _sawtooth_sounding():
    """A sounding whose outflow level jumps down at ``p* = 93,126.98 Pa``, where ``F`` jumps up."""
    p = np.geomspace(1000.0, 80.0, 50) * 100.0
    buoyancy = np.where(p >= 40_000.0, -8.0, np.where(p >= 12_000.0, 2.70, -10.0))
    buoyancy = np.where(p >= 60_000.0, 35.0, buoyancy)
    return buoyancy_profile_sounding(
        "sawtooth", p, buoyancy, p_tie=93_000.0, r_surface=0.018, t_surface=299.0
    )


def test_outflow_jump_sawtooth_finds_highest_continuous_root():
    """A ~9 Pa positive sawtooth wedge at a downward outflow jump is not stepped over.

    F(p*+) = +3.0 Pa > 0 > F(p*-) = -2328 Pa: the solver must bisect the outflow-branch shift and
    return the highest-pressure continuous root (~93,131.9 Pa).
    """
    res = _solve(_sawtooth_sounding(), ck_cd=10.335)
    assert res.status in (Status.OK, Status.OK_MULTIPLE_EQUILIBRIA)
    assert res.diagnostics.p_rmw > 93_120.0
    assert abs(res.diagnostics.residual) <= 1e-8


# C_k / C_D just below the value at which the sawtooth wedge closes: F(p*+) = +0.018 Pa (wedge
# 0.015 Pa wide) and F(p*+) = +2e-6 Pa (wedge 2e-6 Pa wide, far narrower than a sweep cell).
_NARROW_WEDGE_CK_CD = (10.34326, 10.34328541)


@pytest.mark.parametrize("ck_cd", _NARROW_WEDGE_CK_CD)
def test_outflow_jump_wedge_narrower_than_a_sweep_cell_holds_the_upper_equilibrium(ck_cd):
    """``F < 0`` at both ends of every cell around the wedge: only ``F(p*+)`` reveals the root.

    Stepping over it returns the deep equilibrium (267 m/s instead of 94 m/s).
    """
    fx = _sawtooth_sounding()
    upper, lower = _pair(fx, ck_cd=ck_cd)
    assert upper.status == Status.OK_MULTIPLE_EQUILIBRIA
    assert 93_126.97 < upper.diagnostics.p_rmw < 93_127.0
    assert abs(upper.diagnostics.residual) <= 1e-8
    assert upper.vmax == pytest.approx(94.4, abs=0.05)
    assert lower.diagnostics.multiple_equilibria
    assert 48_000.0 < lower.diagnostics.p_rmw < 48_100.0


def test_slope_bound_certifies_the_single_outflow_switch_at_the_sawtooth_jump():
    """Around the jump there is no bound on ``G'``, but one on either side of a single switch."""
    ctx, _, _, _ = _candidate(_sawtooth_sounding(), ck_cd=_NARROW_WEDGE_CK_CD[0])
    a, b = 93_126.0, 93_128.0
    assert not g_slope_bounds(a, b, ctx)[2]
    assert not g_slope_bounds(a, b, ctx, uniqueness=True)[2]
    assert g_slope_bounds_by_outflow(a, b, ctx, allow_switch=False)[0] == 0
    n, p_split, dg_lo, dg_hi, dg_lo_up, dg_hi_up = g_slope_bounds_by_outflow(a, b, ctx)
    assert n == 2
    g = {p: _eval_ctx_residual(p, ctx)[0] + p for p in (a, a + 0.5, b - 0.5, b)}
    # The outflow level is the cold upper block below the jump and the warm lower block above.
    assert _eval_ctx_residual(a + 0.5, ctx)[1].p_outflow < p_split
    assert _eval_ctx_residual(b - 0.5, ctx)[1].p_outflow > p_split
    assert dg_lo_up <= (g[a + 0.5] - g[a]) / 0.5 <= dg_hi_up
    assert dg_lo <= (g[b] - g[b - 0.5]) / 0.5 <= dg_hi
    assert dg_lo_up > 1.0 > 0.0 > dg_hi
    # Away from the jump the cell has one block and the ordinary bound.
    n_above, _, lo_above, hi_above, _, _ = g_slope_bounds_by_outflow(93_200.0, 93_300.0, ctx)
    assert n_above == 1
    assert (lo_above, hi_above, True) == g_slope_bounds(93_200.0, 93_300.0, ctx)


@pytest.mark.parametrize("ck_cd", _NARROW_WEDGE_CK_CD)
def test_lowest_equilibrium_finds_a_wedge_narrower_than_a_sweep_cell(ck_cd):
    """The upward sweep, started below the jump where ``F < 0``, finds the same wedge."""
    ctx, _, _, cand = _candidate(_sawtooth_sounding(), ck_cd=ck_cd)
    f_below, s_below = _eval_ctx_residual(93_126.0, ctx)
    f_above, s_above = _eval_ctx_residual(93_128.0, ctx)
    assert s_below.ok and s_above.ok and f_below < -2000.0 and -2.0 < f_above < 0.0
    found, root, _, tier = lowest_equilibrium(93_126.0, 93_128.0, cand, False, ctx)
    assert tier == SolverTier.EXCEPTIONAL
    assert found and root.err == 0 and not root.is_jump
    assert 93_126.97 < root.p_rmw < 93_127.0
    assert abs(root.f_rmw) <= 1e-8


def test_switch_bisection_stops_once_the_sign_of_f_is_settled_on_both_sides():
    """Beside a switch that is no equilibrium, ``F`` keeps the sign of the bracket end."""
    ctx, _, _, cand = _candidate(_sawtooth_sounding(), ck_cd=10.335)
    a, b = 93_126.5, 93_127.5
    n, p_split, dg_lo, dg_hi, dg_lo_up, dg_hi_up = g_slope_bounds_by_outflow(a, b, ctx)
    assert n == 2
    fa, sa = _eval_ctx_residual(a, ctx)
    fb, sb = _eval_ctx_residual(b, ctx)
    lo, f_lo, s_lo, hi, f_hi, s_hi, ok, evals = _outflow_switch_sides(
        a, fa, sa, b, fb, sb, p_split, (dg_lo, dg_hi), (dg_lo_up, dg_hi_up), ctx
    )
    assert ok and f_lo < 0.0 < f_hi
    assert hi - lo > 1e-3 and evals <= 10  # 27 evaluations down to the root tolerance
    assert (s_lo.p_outflow > p_split) != (s_hi.p_outflow > p_split)
    for p in np.linspace(lo, hi, 41):
        f, state = _eval_ctx_residual(p, ctx)
        same_side_as_lo = (state.p_outflow > p_split) == (s_lo.p_outflow > p_split)
        assert (f < 0.0) == same_side_as_lo
    # The sweep that meets this switch finds the root above it without closing onto the switch.
    found, root, sweep_evals, _ = lowest_equilibrium(93_126.0, 93_140.0, cand, False, ctx)
    assert found and root.p_rmw == pytest.approx(93_131.8748, abs=1e-3)
    assert sweep_evals <= 12


@pytest.mark.parametrize(
    ("t_par", "humidity", "thermo", "holds"),
    [
        (300.0, 0.9, EMANUEL_THERMO, True),
        (371.0, 0.9, EMANUEL_THERMO, True),
        (385.0, 0.9, EMANUEL_THERMO, False),
        (385.0, 0.9, PHYSICAL_THERMO, True),
        # A supersaturated launch warms as it equilibrates, to at most 378.5 K here.
        (371.0, 1.073, EMANUEL_THERMO, False),
    ],
)
def test_dry_adiabat_floor_is_used_only_where_no_ascent_is_colder(t_par, humidity, thermo, holds):
    """Above about 372 K, Emanuel's constants let a moist ascent cool faster than the dry one."""
    es = saturation_vapor_pressure(t_par, thermo)
    par = _make_parcel(t_par, humidity * es, False, thermo)
    assert _dry_adiabat_is_coldest(par, thermo) == holds
    p = max(100_000.0, 2.0 * es)
    launch = _make_launch(par, p, math.log(p), thermo)
    state, ok = _step(p, math.log(p), par, launch, (t_par, launch.r, math.log(p)), thermo)
    assert ok
    coldest = 1.0
    for pj in p * np.exp(-np.linspace(0.02, 2.0, 30)):
        state, ok = _step(float(pj), math.log(pj), par, launch, state, thermo)
        assert ok
        coldest = min(coldest, state[0] / (t_par * (pj / p) ** (thermo.rd / thermo.cpd)))
    if holds:
        assert coldest >= 1.0
    elif humidity <= 1.0:
        assert coldest < 1.0 - 1e-6


def test_sounding_reaching_the_mesosphere_and_the_lowest_supported_p_top():
    """Levels above ``p_top`` are ignored however high the sounding reaches."""
    p = np.geomspace(100_000.0, 1.0, 80)
    column = {
        "sst": 285.0,
        "msl": 101_000.0,
        "p": p,
        "t": np.maximum(185.0, 250.0 * (p / 1.0e5) ** 0.10),
        "specific_humidity": 1.0e-3 * (p / 1.0e5) ** 2.5,
    }
    default = potential_intensity(**column)
    assert default.status == Status.OK and default.vmax > 50.0
    default_vmax = default.vmax
    one_hpa = potential_intensity(**column, options=PotentialIntensityOptions(p_top=100.0))
    assert one_hpa.status == Status.OK
    assert one_hpa.vmax == pytest.approx(default.vmax, rel=1e-12)
    # The documented limit: at 1 Pa the parcel is colder than Bolton's formula reaches.
    no_top = potential_intensity(**column, options=PotentialIntensityOptions(p_top=0.0))
    assert no_top.status == Status.SOLVER_NONCONVERGENCE

    # The limit follows the dry adiabat from the lowest level. Polar winter air at 212 K
    # passes 29.75 K between 2 hPa and 1 hPa, the two highest ERA5 pressure levels.
    # fmt: off
    era5 = 100.0 * np.array([
        1000, 975, 950, 925, 900, 875, 850, 825, 800, 775, 750, 700, 650, 600, 550, 500, 450,
        400, 350, 300, 250, 225, 200, 175, 150, 125, 100, 70, 50, 30, 20, 10, 7, 5, 3, 2, 1.0,
    ])
    # fmt: on
    polar = {
        "sst": 271.55,
        "msl": 104_500.0,
        "p": era5,
        "t": np.maximum(200.0, 212.0 * (era5 / era5[0]) ** 0.19),
        "specific_humidity": 5.0e-5 * (era5 / era5[0]) ** 3,
    }
    kappa = EMANUEL_THERMO.rd / EMANUEL_THERMO.cpd
    assert 212.0 * (100.0 / era5[0]) ** kappa < 29.75 < 212.0 * (200.0 / era5[0]) ** kappa
    default = potential_intensity(**polar)
    two_hpa = potential_intensity(**polar, options=PotentialIntensityOptions(p_top=200.0))
    assert two_hpa.status == default.status == Status.OK
    assert two_hpa.vmax == pytest.approx(default.vmax, rel=1e-12)
    one_hpa = potential_intensity(**polar, options=PotentialIntensityOptions(p_top=100.0))
    assert one_hpa.status == Status.SOLVER_NONCONVERGENCE

    # Above that level the moisture decides. The dry adiabat from 300 K is at 24 K at 15 Pa
    # and at 30 K near 30 Pa: of two tropical columns one fails with p_top = 15 Pa and the
    # moister one solves, and both solve with p_top = 31 Pa, to the wind of the default.
    high = np.geomspace(100_000.0, 15.0, 80)
    warm = {
        "sst": 302.0,
        "msl": 101_000.0,
        "p": high,
        "t": np.maximum(192.0, 300.0 * (high / 1.0e5) ** 0.14),
    }
    assert 300.0 * (15.0 / 1.0e5) ** kappa < 25.0 and 300.0 * (31.0 / 1.0e5) ** kappa > 29.75
    statuses = {}
    for r0 in (0.010, 0.015):
        moist = {**warm, "mixing_ratio": r0 * (high / 1.0e5) ** 2.5}
        statuses[r0] = potential_intensity(
            **moist, options=PotentialIntensityOptions(p_top=15.0)
        ).status
        covered = potential_intensity(**moist, options=PotentialIntensityOptions(p_top=31.0))
        assert covered.status == Status.OK
        assert covered.vmax == pytest.approx(potential_intensity(**moist).vmax, rel=1e-12)
    assert statuses == {0.010: Status.SOLVER_NONCONVERGENCE, 0.015: Status.OK}

    # The unit check of bare arrays reads the ignored levels too: NaN marks missing data.
    filled = np.where(p < 5000.0, 2.0, column["specific_humidity"])
    with pytest.raises(ValueError, match="values > 1.0"):
        potential_intensity(**{**column, "specific_humidity": filled})
    masked = np.where(p < 5000.0, np.nan, column["specific_humidity"])
    res = potential_intensity(**{**column, "specific_humidity": masked})
    assert res.status == Status.OK and res.vmax == pytest.approx(default_vmax, rel=1e-12)


def test_ok_outflow_ambiguous_compact_synthetic_column():
    """A compact synthetic column collapses onto an outflow jump: OK_OUTFLOW_AMBIGUOUS."""
    # fmt: off
    t = np.array([
        295.0, 302.77389849, 296.47919845, 300.35655633, 305.78463337,
        301.48077333, 297.17705384, 300.83506704, 305.48841361,
    ])
    # fmt: on
    p = 96_000.0 * np.exp(-0.0075 * np.arange(-1, 8))
    r = _with(np.full(9, 0.008), 3, 0.018)
    res = _solve(SoundingFixture("outflow_ambiguous", 300.0, 96_020.0, p, t, r), ck_cd=2.7860535)
    assert res.status == Status.OK_OUTFLOW_AMBIGUOUS
    assert math.isclose(res.diagnostics.p_rmw, 96_000.0, abs_tol=1e-3)
    assert math.isclose(res.vmax, 4.79246, rel_tol=1e-4)
    assert math.isclose(res.diagnostics.residual, 0.01591, abs_tol=5e-4)


def _rmw_state(
    cape_s=1200.0, cape_b=400.0, p_out=20_000.0, out_st=PARCEL_OK, p_lfc=95_000.0, p_next=math.nan
) -> RmwState:
    """Build a state; the defaults describe a positive-PI column with outflow at 200 hPa."""
    capes = {"cape_boundary": cape_b, "cape_saturated": cape_s, "rat": 1.45, "tv_surface": 302.0}
    plume = {"t_outflow": 205.0, "p_outflow": p_out, "p_lfc": p_lfc, "p_next_plume": p_next}
    return RmwState(**capes, **plume, outflow_status=out_st, failure_status=0, ok=True)


NO_PLUME = {"cape_s": 0.0, "p_out": math.nan}


@pytest.mark.parametrize(
    "lo, hi, dissipative_heating, expected",
    [
        ({"p_out": 60_000.0}, {"p_out": 20_000.0}, False, False),
        # Buoyancy-onset sentinel (p_out NaN vs finite): a jump iff cape_boundary > 0.
        ({}, {**NO_PLUME, "cape_b": 0.0}, True, False),
        ({}, {**NO_PLUME, "cape_b": 250.0}, True, True),
        (NO_PLUME, NO_PLUME, True, False),
        (
            {"p_lfc": 55_000.0, "p_out": 18_000.0},
            {"p_lfc": 95_000.0, "p_out": 60_000.0},
            True,
            True,
        ),
        ({"p_out": 18_000.0}, {"p_out": 50_000.0, "p_next": 40_000.0}, True, True),
        ({"p_out": 20_000.0}, {"p_out": 60_000.0}, True, True),  # > 0.5 in log p
        ({"p_out": 19_500.0}, {"p_out": 20_000.0}, True, False),
    ],
    ids=[
        "no-dissipative-heating",
        "onset-zero-boundary-cape",
        "onset-with-boundary-cape",
        "both-without-plume",
        "lo-lfc-above-hi-outflow",
        "next-plume-separates-outflows",
        "large-log-p-jump",
        "smooth-same-plume",
    ],
)
def test_has_outflow_jump_branches(lo, hi, dissipative_heating, expected):
    jump = _has_outflow_jump(_rmw_state(**lo), _rmw_state(**hi), dissipative_heating)
    assert bool(jump) is expected


def test_classify_equilibrium_status_precedence():
    """Zero-PI statuses survive ``has_multiple``; else AMBIGUOUS > TOP_TRUNCATED > MULTIPLE > OK."""
    no_buoy = _rmw_state(cape_s=0.0, cape_b=0.0, p_out=math.nan, out_st=PARCEL_NO_BUOYANCY)
    subcrit = _rmw_state(cape_s=300.0, cape_b=500.0, p_out=25_000.0, out_st=PARCEL_OK)
    pos = _rmw_state()
    top = _rmw_state(out_st=PARCEL_TOP_TRUNCATED, p_out=5000.0)
    cases = [
        ((no_buoy, no_buoy, 0.0, False, True), Status.ZERO_NO_BUOYANCY),
        ((subcrit, subcrit, 0.0, False, True), Status.ZERO_SUBCRITICAL),
        ((pos, pos, 50.0, False, False), Status.OK),
        ((pos, pos, 50.0, False, True), Status.OK_MULTIPLE_EQUILIBRIA),
        ((top, top, 50.0, False, True), Status.OK_TOP_TRUNCATED),
        ((top, pos, 50.0, True, True), Status.OK_OUTFLOW_AMBIGUOUS),
    ]
    for args, expected in cases:
        assert _classify_equilibrium_status(*args) == int(expected), expected.name


def test_multiple_stable_equilibria_flag_and_upper_vs_lower_selection():
    """The CIN-capped sounding flags OK_MULTIPLE_EQUILIBRIA and honors the equilibrium option."""
    upper, lower, _ = _check_pair(CAPPED, {"ck_cd": 5.5}, (MULTI, TOP), (None, None))
    assert upper.ok and lower.ok
    # Both are genuine fixed points, on a shallow and on a deep outflow branch.
    assert upper.diagnostics.p_rmw > 96_000.0
    assert lower.diagnostics.p_rmw < 85_000.0
    assert upper.p_outflow > 60_000.0
    assert lower.p_outflow < 15_000.0
    assert upper.vmax > 40.0
    assert lower.vmax > 2.0 * upper.vmax


# (sst, ck_cd, allowed (upper, lower) statuses, (upper, lower) p_rmw target)
CAPPED_PAIRS = [
    (304.0, 5.75, (MULTI, MULTI + TOP), ((96_000.0, 98_500.0), (50_000.0, 56_000.0))),
    # F dips negative just above the first deep probe, across a shallow-to-deep outflow shift
    (306.0, 3.8, (MULTI, TOP), ((89_500.0, 91_000.0), (74_000.0, 74_100.0))),
    # narrow pairs
    (307.5, 3.0, (None, None), (88_881.52, 73_161.90)),
    (303.0, 6.25, (None, None), (97_481.08, 54_111.87)),
    (302.5, 6.75, (None, None), (97_509.59, 53_925.82)),
    (302.0, 7.25, (None, None), (97_578.68, 54_063.12)),
]


@pytest.mark.parametrize(
    "sst, ck_cd, statuses, targets",
    CAPPED_PAIRS,
    ids=[f"sst{c[0]}-ck{c[1]}" for c in CAPPED_PAIRS],
)
def test_capped_bistable_pairs_match_oracle_or_pins(sst, ck_cd, statuses, targets):
    _check_pair(CAPPED._replace(sst=sst), {"ck_cd": ck_cd}, statuses, targets, abs_tol=0.1)


def test_capped_grid_lower_equilibria_are_distinct_fixed_points():
    multi_grid_count = 0
    for sst in (302.0, 304.0, 306.0):
        for ck in (4.5, 5.25, 5.75, 6.5):
            fx = CAPPED._replace(sst=sst)
            upper = _solve(fx, ck_cd=ck, equilibrium="upper")
            if upper.diagnostics.multiple_equilibria:
                multi_grid_count += 1
                lower = _solve(fx, ck_cd=ck, equilibrium="lower")
                assert abs(lower.diagnostics.residual) <= 1e-7, (sst, ck)
                assert lower.diagnostics.p_rmw < upper.diagnostics.p_rmw - 1000.0, (sst, ck)
    assert multi_grid_count >= 3


def test_zero_pi_at_msl_with_deeper_equilibrium_keeps_zero_status():
    """Zero PI at ambient MSL keeps ZERO_NO_BUOYANCY on "upper" yet records the deeper root."""
    p = CAPPED.p
    buoyancy = np.where(p >= 14_000.0, -0.5, -25.0)
    fx = buoyancy_profile_sounding(
        "zero_at_msl", p, buoyancy, p_tie=95_000.0, r_surface=0.017, t_surface=303.0
    )
    upper, lower = _pair(fx._replace(sst=301.0), ck_cd=10.0)
    assert upper.status == Status.ZERO_NO_BUOYANCY
    assert upper.vmax == 0.0 and upper.pmin == 101_000.0
    assert upper.diagnostics.multiple_equilibria is True
    assert lower.status == Status.OK_TOP_TRUNCATED
    assert lower.diagnostics.multiple_equilibria is True
    assert abs(lower.diagnostics.residual) <= 1e-8
    assert math.isclose(lower.diagnostics.p_rmw, 55_198.42, abs_tol=0.1)


def test_supersaturated_boundary_launch_level_crossing_continuity():
    """A near-saturated boundary parcel crossing 950 hPa stays C0 continuous."""
    # 99% RH at 1000 hPa is slightly supersaturated at p_msl.
    fx = FRANCINE._replace(r=_with(FRANCINE.r, 0, 0.02046101792742231))
    r_lo, r_mid, r_hi = (_solve(fx._replace(sst=sst)) for sst in (303.0700, 303.0701, 303.0702))
    for res in (r_lo, r_mid, r_hi):
        assert res.status == Status.OK
        assert abs(res.diagnostics.residual) <= 1e-8
    assert r_lo.diagnostics.p_rmw > 95_000.0 > r_mid.diagnostics.p_rmw > r_hi.diagnostics.p_rmw
    assert r_lo.vmax < r_mid.vmax < r_hi.vmax
    assert math.isclose(r_mid.diagnostics.p_rmw, 94_999.95187, abs_tol=1e-3)
    assert math.isclose(r_mid.vmax, 69.51588, abs_tol=1e-3)


def test_humidity_supersaturation_elevated_sounding_and_negative_q_screen():
    """Environmental humidity screen, elevated-launch equilibration and the negative-q rule."""
    fx = FRANCINE
    # A gross mid-level spike (0.5 kg/kg) is unphysical; a mild 1.15 e_s supersaturation is not.
    assert _pi(fx._replace(r=_with(fx.r, 10, 0.5))).status == Status.UNPHYSICAL_INPUT
    es_10 = saturation_vapor_pressure(float(fx.t[10]), EMANUEL_THERMO)
    r_mild = mixing_ratio(1.15 * es_10, float(fx.p[10]), EMANUEL_THERMO)
    assert _pi(fx._replace(r=_with(fx.r, 10, r_mild))).status == Status.OK

    # A g/kg-as-kg/kg unit error that stays below 10 g/kg (175 hPa: 0.00521 kg/kg at 215.33 K,
    # e/e_s = 58.36) is unphysical, while 0.3 g/kg of sensor noise at 100 hPa (-79 C) passes.
    hawaii = corpus_sounding("era5_multiroot_hawaii_feb_1995")
    assert _pi(hawaii, equilibrium="lower").status == Status.OK_MULTIPLE_EQUILIBRIA
    j_175 = _level(hawaii, 17_500.0)
    unit_error = hawaii._replace(r=_with(hawaii.r, j_175, hawaii.r[j_175] * 1000.0))
    assert _pi(unit_error, equilibrium="lower").status == Status.UNPHYSICAL_INPUT
    cold_noise = fx._replace(r=_with(fx.r, _level(fx, 10_000.0), 3e-4))
    assert _pi(cold_noise).status == Status.OK

    # Unsaturated elevated sounding (450-50 hPa kept, 90% RH at 450 hPa, msl 1010 hPa): the
    # model-generated eyewall boundary parcel equilibrates at launch instead of failing.
    elevated = _levels(EXAMPLE, EXAMPLE.p <= 45_000.0)
    es_450 = saturation_vapor_pressure(float(elevated.t[0]), EMANUEL_THERMO)
    r_450 = mixing_ratio(0.90 * es_450, float(elevated.p[0]), EMANUEL_THERMO)
    res_elevated = _pi(elevated._replace(r=_with(elevated.r, 0, r_450)))
    assert res_elevated.status == Status.OK_TOP_TRUNCATED
    assert res_elevated.vmax > 100.0

    # Slightly negative ERA5 spectral-ringing humidity (-1.5e-6 kg/kg) is unphysical unless
    # clipped to zero.
    q_neg = _with(EXAMPLE.r / (1.0 + EXAMPLE.r), _level(EXAMPLE, 40_000.0), -1.5e-6)
    assert _pi(EXAMPLE, specific_humidity=q_neg).status == Status.UNPHYSICAL_INPUT
    res_clip = _pi(EXAMPLE, specific_humidity=np.clip(q_neg, 0.0, None))
    assert res_clip.status == Status.OK
    assert res_clip.vmax > 70.0


def test_evaluation_budget_no_ck_cd_cliff_and_clean_public_signature():
    """No cost cliff for ck_cd > 1 or equilibrium="lower"; no private parameter leaks."""
    assert "_units_verified" not in inspect.signature(potential_intensity).parameters

    for name in ("example", "francine_issue77", "arabian_sea"):
        fx = SOUNDING_FIXTURES[name]
        for ck in (0.9, 1.0001, 1.1, 1.5):
            evals = int(_solve(fx, ck_cd=ck, equilibrium="upper").diagnostics.evaluations)
            assert evals <= 12, (name, ck, evals)
        evals = int(_solve(fx, ck_cd=0.9, equilibrium="lower").diagnostics.evaluations)
        assert evals <= 30, (name, evals)


def test_search_tier_records_work_even_on_failure():
    """Escalation is independent of convergence and the number of roots."""
    for fx, options, tier, status in (
        (EXAMPLE._replace(sst=np.nan), {}, SolverTier.NOT_RUN, Status.MISSING_SST),
        (EXAMPLE, {}, SolverTier.ORDINARY, Status.OK),
        (EXAMPLE, {"ck_cd": 1.5}, SolverTier.REFINED, Status.OK),
        (corpus_sounding("era5_bimodal_capped_plume_2013"), {}, SolverTier.GLOBAL, Status.OK),
        (
            DEEP._replace(sst=342.0),
            {"ck_cd": 10.34328541},
            SolverTier.GLOBAL,
            Status.HYPERCANE_NO_EQUILIBRIUM,
        ),
        (
            _sawtooth_sounding(),
            {"ck_cd": 10.34328541},
            SolverTier.EXCEPTIONAL,
            Status.OK_MULTIPLE_EQUILIBRIA,
        ),
    ):
        result = _solve(fx, **options)
        assert result.status == status
        assert result.diagnostics.solver_tier is tier
        assert result.diagnostics.adversarial is (tier >= SolverTier.GLOBAL)


@pytest.mark.parametrize("parallel", [False, True])
def test_search_tier_is_per_column_and_independent_of_root_choice(parallel):
    fx = corpus_sounding("era5_multiroot_japan_oct_2013")
    for choice in ("upper", "lower"):
        result = potential_intensity(
            sst=np.array([fx.sst, np.nan]),
            msl=fx.msl,
            p=fx.p,
            t=fx.t,
            mixing_ratio=fx.r,
            diagnostics=True,
            parallel=parallel,
            options=PotentialIntensityOptions(equilibrium=choice),
        )
        diag = result.diagnostics
        assert diag.solver_tier.dtype == np.int8
        np.testing.assert_array_equal(diag.solver_tier, [SolverTier.GLOBAL, SolverTier.NOT_RUN])
        np.testing.assert_array_equal(diag.adversarial, [True, False])


def test_era5_deeper_candidate_does_not_hide_the_upper_equilibrium():
    """Off Japan the predictor finds 28.68 m/s first. The default root gives 25.64 m/s."""
    fx = corpus_sounding("era5_multiroot_japan_oct_2013")
    # Bracket each crossing independently of the predictor and the sweep order.
    _check_pair(fx, {}, (MULTI, MULTI), ((99_080.0, 99_100.0), (98_910.0, 98_925.0)))


def test_uniqueness_proof_and_sweeps_on_single_root_and_era5_multi_root_profiles():
    """An ordinary profile is proved single-root; a bimodal one is left to the sweeps."""
    # Ordinary deep-tropical profile: F > 0 is shown up to a point below the root, G' < 1 beyond.
    ctx, f_msl, state_msl, cand = _candidate(EXAMPLE)
    proved, p_clear, p_neg, tier = is_only_equilibrium(cand.p_rmw, f_msl, ctx)
    assert tier == SolverTier.ORDINARY
    assert proved
    assert ctx.p_floor < p_clear < cand.p_rmw
    # The sweeps agree: the highest equilibrium is the candidate and there is none below it.
    upper, _, _ = highest_equilibrium(f_msl, state_msl, ctx.p_msl, cand, True, ctx)
    assert upper.err == 0 and upper.p_rmw == cand.p_rmw
    found, _, _, _ = lowest_equilibrium(
        ctx.p_floor, cand.p_rmw - _DISTINCT_ROOT_SEP_PA, cand, True, ctx
    )
    assert found is False

    # A strong storm sits far below the surface: G' < 1 does not hold all the way up, so the
    # proof also has to show F < 0 from the top down to a point above the root.
    ctx, f_msl, _, cand = _candidate(EXAMPLE, ck_cd=1.5)
    proved, p_clear, p_neg, tier = is_only_equilibrium(cand.p_rmw, f_msl, ctx)
    assert tier == SolverTier.REFINED
    assert proved
    assert p_clear < cand.p_rmw < p_neg < launch_pressure_cap(ctx.env, ctx.opts)

    # Bimodal ERA5 multi-root profile: the proof is undecided and the sweeps isolate both roots.
    mozambique = corpus_sounding("era5_multiroot_mozambique_channel_aug_2020")
    ctx, f_msl, state_msl, cand = _candidate(mozambique)
    proved, p_clear, p_neg, _ = is_only_equilibrium(cand.p_rmw, f_msl, ctx)
    assert not proved
    upper, evals_upper, _ = highest_equilibrium(f_msl, state_msl, p_neg, cand, True, ctx)
    assert upper.err == 0
    found, lower, evals_lower, _ = lowest_equilibrium(
        p_clear, upper.p_rmw - _DISTINCT_ROOT_SEP_PA, cand, True, ctx
    )
    assert found is True
    assert lower.err == 0
    assert p_clear < lower.p_rmw < upper.p_rmw - _DISTINCT_ROOT_SEP_PA
    assert abs(lower.f_rmw) < 1e-6 and abs(upper.f_rmw) < 1e-6
    assert evals_upper + evals_lower <= 20


@pytest.mark.parametrize(
    "name, delta_sst, bracket, tier",
    [
        # A final slope check proves uniqueness after pressure exclusion stalls.
        ("era5_bimodal_capped_plume_2013", -0.01, (98_540.0, 98_550.0), SolverTier.REFINED),
        # The lower sweep reaches the pressure tolerance near the sounding top.
        ("era5_classic_deep_tropics_2013", 6.5, (80_250.0, 80_260.0), SolverTier.EXCEPTIONAL),
    ],
)
def test_single_equilibrium_near_an_outflow_transition(name, delta_sst, bracket, tier):
    """Perturb only SST and check both selections against an independently bracketed root."""
    base = corpus_sounding(name)
    fx = base._replace(sst=base.sst + delta_sst)
    wind, _, _, _, pressure = oracle_potential_intensity(fx, bracket=bracket)
    for result in _pair(fx):
        assert result.status == Status.OK
        assert result.diagnostics.solver_tier is tier
        assert not result.diagnostics.multiple_equilibria
        assert result.diagnostics.p_rmw == pytest.approx(pressure, abs=1e-6)
        assert result.vmax == pytest.approx(wind, abs=1e-8)


def test_numba_disabled_pure_python_fallback_parity():
    """TCPYPI_DISABLE_NUMBA=1 reproduces all 13 fixtures under two option sets to 1e-14."""
    expected = solve_all_fixtures()
    env = os.environ.copy()
    env["TCPYPI_DISABLE_NUMBA"] = "1"
    env["PYTHONPATH"] = f"{REPO_ROOT / 'src'}{os.pathsep}{REPO_ROOT / 'tests'}"
    code = (
        "import json; from fixtures import solve_all_fixtures; "
        "from tcpyPI._numba import NUMBA_DISABLED; assert NUMBA_DISABLED; "
        "print(json.dumps(solve_all_fixtures()))"
    )
    actual = json.loads(_run_python(code, env))
    assert len(actual) == len(expected)
    for exp, act in zip(expected, actual, strict=True):
        row = (exp["opt_idx"], exp["name"])
        assert (act["opt_idx"], act["name"]) == row
        for key in ("status", "evaluations", "multiple_equilibria"):
            assert act[key] == exp[key], (row, key)
        for key in ("vmax", "pmin", "t_outflow", "p_outflow", "p_rmw"):
            ev, av = float(exp[key]), float(act[key])  # type: ignore[arg-type]
            if math.isnan(ev):
                assert math.isnan(av), (row, key)
            else:
                assert math.isclose(av, ev, rel_tol=1e-14, abs_tol=0.0), (row, key)


def test_numba_disable_jit_runs_the_pure_python_kernels():
    """Numba's own ``NUMBA_DISABLE_JIT=1`` leaves no dispatcher to cache; import must still work."""
    env = os.environ.copy()
    env.pop("TCPYPI_DISABLE_NUMBA", None)
    env["NUMBA_DISABLE_JIT"] = "1"
    env["PYTHONPATH"] = f"{REPO_ROOT / 'src'}{os.pathsep}{REPO_ROOT / 'tests'}"
    code = "from tcpyPI._numba import NUMBA_DISABLED; assert NUMBA_DISABLED; " + CACHE_PROBE
    assert _run_python(code, env) == str(int(Status.OK))


def _set_tree_mode(root_dir: Path, dir_mode: int, file_mode: int) -> None:
    """chmod a tree: top-down when granting write permission, bottom-up when revoking it."""
    paths = [root_dir, *sorted(root_dir.rglob("*"))]
    for path in paths if dir_mode & 0o200 else reversed(paths):
        path.chmod(dir_mode if path.is_dir() else file_mode)


CACHE_PROBE = (
    "from fixtures import SOUNDING_FIXTURES; import tcpyPI; fx = SOUNDING_FIXTURES['example']; "
    "r = tcpyPI.potential_intensity(sst=fx.sst, msl=fx.msl, p=fx.p, t=fx.t, mixing_ratio=fx.r); "
    "print(int(r.status))"
)
IMPORT_RACE = """\
import importlib, threading, numba
before = numba.config.CACHE_DIR
bar = threading.Barrier(3)
errs = []
def _imp(mod):
    try:
        bar.wait()
        m = importlib.import_module(mod)
        if mod == 'ext_numba_user':
            assert m.add1(2.0) == 3.0
        assert numba.config.CACHE_DIR == before
    except BaseException as exc:
        errs.append(repr(exc))
mods = ('tcpyPI.legacy', 'ext_tcpypi_user', 'ext_numba_user')
ts = [threading.Thread(target=_imp, args=(mod,)) for mod in mods]
for t in ts: t.start()
for t in ts: t.join()
assert not errs, errs
assert numba.config.CACHE_DIR == before
print('OK')
"""


def test_numba_cross_module_source_edit_invalidates_cache(tmp_path):
    """A cross-module source edit invalidates every per-dispatcher cache location.

    Covers a writable in-tree cache, an explicit NUMBA_CACHE_DIR and a read-only install (per-user
    cache), plus a concurrent-import race that must never mutate ``numba.config.CACHE_DIR``.
    """
    if NUMBA_DISABLED:
        pytest.skip("Numba JIT disabled via TCPYPI_DISABLE_NUMBA=1.")

    pkg_root, ro_root = tmp_path / "pkg", tmp_path / "ro_pkg"
    # Other test workers write byte-code into the live __pycache__ while this copy runs.
    skip_pycache = shutil.ignore_patterns("__pycache__")
    for root in (pkg_root, ro_root):
        shutil.copytree(REPO_ROOT / "src" / "tcpyPI", root / "tcpyPI", ignore=skip_pycache)
    # A legacy in-tree nbcache-* directory must be pruned on import.
    legacy_nb = pkg_root / "tcpyPI" / "__pycache__" / "nbcache-deadbeef"
    legacy_nb.mkdir(parents=True)
    nb_cache, xdg_cache, fake_home = (tmp_path / d for d in ("nbcache", "xdg_cache", "home"))
    for cache_dir in (nb_cache, xdg_cache, fake_home):
        cache_dir.mkdir()

    base_env = os.environ.copy()
    for var in ("TCPYPI_DISABLE_NUMBA", "TCPYPI_DISABLE_NUMBA_CACHE", "NUMBA_CACHE_DIR"):
        base_env.pop(var, None)
    base_env["PYTHONPATH"] = f"{pkg_root}{os.pathsep}{REPO_ROOT / 'tests'}"
    env_shared = {**base_env, "NUMBA_CACHE_DIR": str(nb_cache)}
    env_ro = {
        **base_env,
        "PYTHONPATH": f"{ro_root}{os.pathsep}{REPO_ROOT / 'tests'}",
        "XDG_CACHE_HOME": str(xdg_cache),
        "HOME": str(fake_home),
    }
    envs = {"in-tree": base_env, "NUMBA_CACHE_DIR": env_shared}
    target = "if ev_j >= pj or _has_unphysical_supersaturation(tj, rj, pj, ev_j, thermo):"

    def assert_probe_status(expected: Status) -> None:
        for install, env in envs.items():
            assert int(_run_python(CACHE_PROBE, env)) == int(expected), install

    try:
        _set_tree_mode(ro_root / "tcpyPI", 0o555, 0o444)
        # Windows os.chmod does not revoke directory write permission (and POSIX root bypasses
        # mode bits); only assert the read-only fallback when the tree is genuinely non-writable.
        ro_enforced = not os.access(ro_root / "tcpyPI", os.W_OK)
        if ro_enforced:
            envs["read-only"] = env_ro

        # 1. Populate the in-tree, NUMBA_CACHE_DIR and (if enforced) per-user caches.
        assert_probe_status(Status.OK)
        assert not legacy_nb.exists()
        assert len(list((pkg_root / "tcpyPI" / "__pycache__").glob("*.nbi"))) > 0
        assert len(list(nb_cache.rglob("*.nbi"))) > 0
        if ro_enforced:
            user_nbis = list(xdg_cache.rglob("*.nbi")) + list(fake_home.rglob("*.nbi"))
            assert len(user_nbis) > 0

        # 2. Edit parcel.py alone (leaving _batch.py untouched) and re-run.
        for root in (pkg_root, ro_root) if ro_enforced else (pkg_root,):
            if root is ro_root:
                _set_tree_mode(ro_root / "tcpyPI", 0o755, 0o644)
            parcel_copy = root / "tcpyPI" / "parcel.py"
            src_txt = parcel_copy.read_text(encoding="utf-8")
            assert target in src_txt
            parcel_copy.write_text(src_txt.replace(target, "if True:"), encoding="utf-8")
            if root is ro_root:
                _set_tree_mode(ro_root / "tcpyPI", 0o555, 0o444)
        assert_probe_status(Status.UNPHYSICAL_INPUT)

        # 3. Concurrent kernel-defining imports must never mutate the global numba.config.CACHE_DIR.
        # The second tcpyPI kernel module lives outside the package: CPython 3.12 raises
        # _DeadlockError when a thread imports a submodule that the package __init__ also imports
        # while another thread is importing the package.
        ext_dir = tmp_path / "ext_pkg"
        ext_dir.mkdir()
        (ext_dir / "ext_numba_user.py").write_text(
            "import numba\n\n@numba.njit(cache=True)\ndef add1(x):\n    return x + 1.0\n",
            encoding="utf-8",
        )
        (ext_dir / "ext_tcpypi_user.py").write_text(
            "import tcpyPI\nfrom tcpyPI.numba import njit\n\n"
            "@njit\ndef add2(x):\n    return x + 2.0\n",
            encoding="utf-8",
        )
        race_path = f"{ext_dir}{os.pathsep}{env_shared['PYTHONPATH']}"
        assert _run_python(IMPORT_RACE, {**env_shared, "PYTHONPATH": race_path}) == "OK"
        assert len(list(nb_cache.rglob("ext_numba_user.add1*.nbi"))) == 1
    finally:
        _set_tree_mode(ro_root / "tcpyPI", 0o755, 0o644)


def test_de_counterexample_1_bistable_without_dissipative_heating():
    """DE counterexample class 1: bistable although dissipative_heating=False.

    The dry Carnot ratio is low (gamma_max = 0.706 <= 0.80) and the outflow gap small (8 K <= 30 K).
    """
    p = np.array([100_000.0, 80_000.0, 65_000.0, 45_000.0, 20_000.0, 12_000.0])
    t = np.array([325.92, 331.10, 324.48, 272.13, 273.38, 265.13])
    r = np.array([0.0128, 0.001, 0.0, 0.0, 0.0, 0.0])
    fx = SoundingFixture("de1", 311.64, 101_000.0, p, t, r)
    options = dict(ck_cd=8.057, dissipative_heating=False, pseudo_adiabatic=True, p_top=12_000.0)
    _check_pair(fx, options, (MULTI, TOP), (100_927.66, 75_591.81), abs_tol=0.1)


def test_de_counterexample_2a_cat_clamp_kink_is_inside_the_slope_bound():
    """DE counterexample class 2a: the cat == 0 clamp kinks F inside a single smooth regime.

    G is constant on the clamped side, so a span crossing the kink must get a slope bound that
    holds both the slope 0 and the slopes of the unclamped side.
    """
    p = np.array([100_000.0, 50_000.0, 10_000.0])
    t = np.array([333.66, 296.11, 197.65])
    r = np.array([0.0121, 0.001, 0.00001])
    fx = SoundingFixture("de2a", 299.61, 101_000.0, p, t, r)
    ctx = _column_context(fx, ck_cd=11.427, pseudo_adiabatic=True, p_top=10_000.0)
    f_lo, _ = _eval_ctx_residual(28_500.0, ctx)
    f_hi, _ = _eval_ctx_residual(29_000.0, ctx)
    assert f_lo + 28_500.0 < ctx.p_msl == f_hi + 29_000.0  # the kink lies in between

    dg_lo, dg_hi, ok = g_slope_bounds(28_500.0, 29_000.0, ctx)
    assert ok
    slopes = _g_secant_slopes(ctx, 28_500.0, 29_000.0, 41)
    assert slopes.min() == 0.0 and slopes.max() > 1.0
    assert dg_lo <= 0.0 and slopes.max() <= dg_hi
    # A span wholly on the clamped side has exactly zero slope.
    assert g_slope_bounds(29_000.0, 29_010.0, ctx) == (0.0, 0.0, True)


def test_de_counterexample_2b_condensate_loading_s_inflection_is_enclosed():
    """DE counterexample class 2b: reversible condensate loading makes F non-unimodal.

    F has two interior extrema on a knot-free, constant-regime, cat > 0 cell; the slope bound
    must hold on every sub-span and contain G' = 1 somewhere.
    """
    p = np.array([100_000.0, 70_000.0, 35_000.0, 10_000.0])
    t = np.array([284.63, 326.24, 304.95, 233.90])
    r = np.array([0.002098, 0.008365, 5e-4, 1e-5])
    fx = SoundingFixture("de2b", 324.10, 101_000.0, p, t, r)
    options = {"ck_cd": 8.221, "pseudo_adiabatic": False, "p_top": 10_000.0}
    ctx = _column_context(fx, **options)
    grid = np.linspace(70_100.0, 94_100.0, 50)
    df = np.diff(np.array([_eval_ctx_residual(float(gp), ctx)[0] for gp in grid]))
    assert int(np.sum(df[:-1] * df[1:] < 0.0)) >= 2  # F' changes sign twice

    found_inflection_box = False
    for a, b in pairwise(float(gp) for gp in grid):
        dg_lo, dg_hi, ok = g_slope_bounds(a, b, ctx)
        assert ok, (a, b)
        slopes = _g_secant_slopes(ctx, a, b, 5)
        assert dg_lo <= slopes.min() and slopes.max() <= dg_hi
        if dg_lo <= 1.0 <= dg_hi:
            found_inflection_box = True
    assert found_inflection_box

    upper, lower = _pair(fx, **options)
    assert upper.ok and lower.ok
    assert upper.diagnostics.multiple_equilibria == lower.diagnostics.multiple_equilibria


def test_boundary_cape_weight_decides_when_a_second_ascent_is_needed():
    """Without heating, alpha is exactly half the exchange coefficient ratio."""
    for ck in (math.nextafter(2.0, 0.0), 2.0, math.nextafter(2.0, math.inf)):
        ctx = _column_context(EXAMPLE, ck_cd=ck, dissipative_heating=False)
        assert needs_full_cape_bounds(ctx) == (ck > 2.0)
        if ck > 2.0:
            lo, _, ok = exact_g_interval_bounds(89_000.0, 95_000.0, ctx)
            assert ok and fast_g_lower_bound(89_000.0, 95_000.0, ctx) == (lo, True)


def test_uniqueness_uses_the_pressure_ceiling_only_when_it_proves_strict_decrease():
    """The same pressure interval needs the exponential bounds for the stronger storm."""
    a, b = 88_000.0, 95_500.0
    ctx = _column_context(EXAMPLE)
    lo, hi, ok = g_slope_bounds(a, b, ctx)
    outer_lo, outer_hi, certified = g_slope_bounds(a, b, ctx, uniqueness=True)
    assert ok and certified and outer_lo < lo <= hi < outer_hi < 1.0

    ctx = _column_context(EXAMPLE, ck_cd=1.5)
    lo, hi, ok = g_slope_bounds(a, b, ctx)
    assert ok and hi < 1.0
    assert g_slope_bounds(a, b, ctx, uniqueness=True) == (lo, hi, ok)


def test_bounds_hold_on_sampled_spans():
    """Zero bound violations on deep, capped, reversible-extreme and fixture soundings.

    Samples the three bounds on G on random spans, and g_slope_bounds both on narrow sub-layer
    spans (against central differences) and on wide random spans (against secant slopes).
    """
    reversible = {"pseudo_adiabatic": False, "p_top": 5000.0}
    cases = [
        (DEEP._replace(sst=303.0), {"ck_cd": 3.2669, "pseudo_adiabatic": True, "p_top": 50.0}),
        (DEEP._replace(sst=342.0), {"ck_cd": 1.8, "pseudo_adiabatic": False, "p_top": 50.0}),
        (CAPPED, {"ck_cd": 5.75, **reversible}),
        (EXAMPLE, {"ck_cd": 1.5, **reversible}),
        (FRANCINE, {"ck_cd": 0.9, **reversible}),
        (EXAMPLE, {"dissipative_heating": False}),
    ]

    rng = np.random.default_rng(20261207)
    narrow_checked = 0
    wide_checked = 0
    for fx, options in cases:
        ctx = _column_context(fx, **options)
        env, p_floor = ctx.env, ctx.p_floor
        p_cap = launch_pressure_cap(env, ctx.opts)
        t_warmest = float(np.max(env.T))

        for _ in range(35):
            u_r, v_r = sorted(rng.uniform(p_floor, fx.msl, size=2))
            if v_r - u_r <= 1.0:
                continue
            g_min, g_max, ok_g = exact_g_interval_bounds(float(u_r), float(v_r), ctx)
            g_fast, ok_f = fast_g_lower_bound(float(u_r), float(v_r), ctx)
            g_free = g_lower_bound_without_ascent(float(u_r), float(v_r), t_warmest, ctx)
            assert ok_g and ok_f
            for gp in np.linspace(u_r, v_r, 15):
                g_val = _eval_ctx_residual(float(gp), ctx)[0] + float(gp)
                assert g_min <= g_val <= g_max
                assert g_fast <= g_val
                assert g_free <= g_val

        # Narrow spans strictly inside each layer.
        for j in range(len(env.p) - 1):
            p_hi = float(env.p[j]) - 1.0
            p_lo = max(p_floor + 1.0, float(env.p[j + 1]) + 1.0)
            if p_hi - p_lo <= 20.0:
                continue
            u_s = p_lo + 0.2 * (p_hi - p_lo)
            v_s = min(p_hi - 1.0, u_s + 250.0)
            if v_s - u_s <= 5.0:
                continue
            dg_lo, dg_hi, ok_d = g_slope_bounds(u_s, v_s, ctx)
            if not ok_d:
                continue
            narrow_checked += 1
            for gp in np.linspace(u_s + 0.1 * (v_s - u_s), v_s - 0.1 * (v_s - u_s), 7):
                eps_p = 1e-4
                fp1, _ = _eval_ctx_residual(float(gp - eps_p), ctx)
                fp2, _ = _eval_ctx_residual(float(gp + eps_p), ctx)
                gp_num = ((fp2 + float(gp + eps_p)) - (fp1 + float(gp - eps_p))) / (2.0 * eps_p)
                assert dg_lo - 1e-6 <= gp_num <= dg_hi + 1e-6

        # Wide spans that cross sounding levels, lifting-condensation kinks and outflow layers.
        for _ in range(40):
            u_w = float(rng.uniform(max(p_floor * 1.01, 0.3 * p_cap), p_cap - 10.0))
            v_w = min(p_cap, u_w + 10.0 ** rng.uniform(1.0, 4.0))
            dg_lo, dg_hi, ok_d = g_slope_bounds(u_w, v_w, ctx)
            outer_lo, outer_hi, ok_outer = g_slope_bounds(u_w, v_w, ctx, uniqueness=True)
            assert ok_outer == ok_d
            if not ok_d:
                continue
            assert outer_lo <= dg_lo <= dg_hi <= outer_hi
            assert (outer_hi < 1.0) == (dg_hi < 1.0)
            wide_checked += 1
            slopes = _g_secant_slopes(ctx, u_w, v_w, 12)
            assert dg_lo - 1e-9 <= slopes.min() and slopes.max() <= dg_hi + 1e-9

    assert narrow_checked >= 25
    assert wide_checked >= 100


def test_dry_surface_bounds_include_the_launch_point_and_nearby_slopes():
    """The zero-vapor limit has a dry boundary parcel even when the sea parcel is moist."""
    ctx = _column_context(EXAMPLE._replace(r=_with(EXAMPLE.r, 0, 0.0)))
    a, b = 92_600.0, 92_610.0
    lo, hi, ok = exact_g_interval_bounds(a, a, ctx)
    assert ok and lo <= a + _eval_ctx_residual(a, ctx)[0] <= hi
    d_lo, d_hi, ok = g_slope_bounds(a, b, ctx)
    slopes = _g_secant_slopes(ctx, a, b, 11)
    assert ok and d_lo <= slopes.min() <= slopes.max() <= d_hi


def test_cape_bounds_hold_at_the_ends_of_a_launch_interval():
    """The first trapezoid of an ascent starts at the launch, not at the bottom of the interval.

    Bounding it as if every parcel passed the bottom of the interval with its thermodynamic
    buoyancy put the lower CAPE bound 4e-6 J/kg above the CAPE of the parcel launched at ``b``.
    """
    fx = SOUNDING_FIXTURES["problematic_1995"]
    env = _column_context(fx).env
    t_par = fx.sst - 12.0
    e_par = saturation_vapor_pressure(t_par, EMANUEL_THERMO)
    a, b = 92493.39602276706, 92495.90500055678
    (cape_lo, cape_hi), _, ok = parcel_cape_and_tout_bounds(
        t_par, e_par, a, b, env, True, True, EMANUEL_THERMO
    )
    cape_fast, _, ok_fast = fast_cape_upper_and_tout_min(
        t_par, e_par, a, b, env, True, True, EMANUEL_THERMO
    )
    assert ok and ok_fast
    for p_launch in (a, 0.5 * (a + b), b):
        r_launch = mixing_ratio(e_par, p_launch, EMANUEL_THERMO)
        cape = lift_parcel_prepared(t_par, r_launch, p_launch, env, True, EMANUEL_THERMO).cape
        assert cape_lo <= cape <= cape_hi
        assert cape <= cape_fast
    assert cape_hi - cape_lo < 0.2  # and the bounds stay tight: the CAPE itself is 47 J/kg


def test_lowest_equilibrium_fails_loudly_below_surface_air_vapor_pole():
    """A sweep from p < e_s(T_0) with T_0 > SST ends in UNPHYSICAL_INPUT, not err == 0."""
    # SST 294 K < T_0 = 299.65 K, so e_s(T_0) > e_s(SST).
    standard = _column_context(DEEP._replace(sst=294.0), ck_cd=2.5, p_top=50.0)
    es_t0 = saturation_vapor_pressure(float(standard.env.T[0]), EMANUEL_THERMO)
    assert es_t0 > standard.es_sst and es_t0 > standard.ev_surface
    assert standard.p_floor >= 1.02 * es_t0
    p_bad = 0.95 * es_t0
    ctx = standard._replace(p_floor=p_bad)  # deliberately unphysical floor, kept hand-built

    f_msl, s_msl = _eval_ctx_residual(101_000.0, ctx)
    assert s_msl.ok
    hint, _ = predict_root(f_msl, s_msl, ctx)
    found, root, _, tier = lowest_equilibrium(p_bad, 100_000.0, hint, False, ctx)
    assert tier == SolverTier.GLOBAL
    assert not found
    assert root.err == int(Status.UNPHYSICAL_INPUT)


def _regrid_log_pressure(fx, p_new):
    """Interpolate a sounding linearly in log-pressure onto ``p_new``."""
    lp_src, lp_dst = np.log(fx.p)[::-1], np.log(p_new)
    t_new = np.interp(lp_dst, lp_src, fx.t[::-1])
    r_new = np.interp(lp_dst, lp_src, fx.r[::-1])
    return fx._replace(p=p_new, t=t_new, r=r_new)


def test_400_level_regridded_soundings_stay_within_evaluation_budget():
    """Bounds that span many sounding levels at once avoid a per-level knot explosion."""
    deep_400 = _regrid_log_pressure(DEEP, np.geomspace(1000.0, 0.5, 400) * 100.0)
    res_cool = _solve(deep_400._replace(sst=295.0), ck_cd=0.9, p_top=50.0)
    assert res_cool.ok
    assert res_cool.diagnostics.evaluations <= 25

    capped_400 = _regrid_log_pressure(CAPPED, np.geomspace(1000.0, 50.0, 400) * 100.0)
    capped_400.t[0] = 299.0
    capped_400.r[0] = 0.017
    upper, lower = _pair(capped_400, ck_cd=5.5, p_top=5000.0)
    assert upper.ok and lower.ok
    assert upper.status == Status.OK_MULTIPLE_EQUILIBRIA
    assert upper.diagnostics.multiple_equilibria is True
    assert lower.diagnostics.multiple_equilibria is True
    assert lower.diagnostics.p_rmw < 85_000.0 < 95_000.0 < upper.diagnostics.p_rmw
    assert upper.diagnostics.evaluations <= 80
