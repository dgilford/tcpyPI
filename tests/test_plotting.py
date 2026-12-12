"""Tests for tcpyPI.plotting Skew-T, buoyancy-region, and multi-branch diagnostic helpers."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest

import tcpyPI
from tcpyPI import EMANUEL_THERMO, PotentialIntensityOptions, PotentialIntensityStatus
from tcpyPI.parcel import prepare_sounding
from tcpyPI.plotting import (
    FixedPointScanCurves,
    ParcelProfileCurves,
    scan_fixed_point_curve,
    trace_parcel_profile,
)
from tcpyPI.thermodynamics import mixing_ratio, saturation_vapor_pressure

CORPUS_PATH = Path(__file__).parent / "data" / "exotic_soundings.json"


def _load_corpus_by_id() -> dict[str, dict]:
    raw = json.loads(CORPUS_PATH.read_text(encoding="utf-8"))
    return {entry["id"]: entry for entry in raw["entries"]}


def _arr(vals: list[float | None]) -> np.ndarray:
    return np.array([np.nan if v is None else float(v) for v in vals], dtype=np.float64)


def test_lazy_plotting_submodule_import() -> None:
    """Accessing tcpyPI.plotting works without eagerly importing matplotlib."""
    mod = tcpyPI.plotting
    assert hasattr(mod, "plot_sounding")
    assert hasattr(mod, "trace_parcel_profile")
    assert hasattr(mod, "scan_fixed_point_curve")


def test_trace_parcel_profile_and_fixed_point_scan_curves() -> None:
    """Pure-NumPy parcel, region, and multi-branch helpers work without matplotlib."""
    by_id = _load_corpus_by_id()

    # 1. Multi-equilibrium sounding exposes >=2 candidate branches & >=2 regions near the tie
    multi = by_id["era5_multiroot_philippine_sea_oct_2013"]
    p = _arr(multi["p_pa"])
    t = _arr(multi["t_k"])
    q = _arr(multi["humidity"])
    r = q / (1.0 - q)
    env, code = prepare_sounding(
        p, t, r, 5000.0, False, False, EMANUEL_THERMO, np.empty(0, dtype=np.float64), False
    )
    assert code == 0

    es = saturation_vapor_pressure(float(multi["sst_k"]), EMANUEL_THERMO)
    p_launch = 100000.0
    r_sat = mixing_ratio(es, p_launch, EMANUEL_THERMO)
    prof = trace_parcel_profile(
        t_parcel=float(multi["sst_k"]),
        r_parcel=r_sat,
        p_parcel=p_launch,
        env=env,
    )
    assert isinstance(prof, ParcelProfileCurves)
    assert len(prof.p_pa) > len(env.p)
    assert np.all(np.diff(prof.p_pa) < 0.0)
    assert len(prof.candidates) >= 2
    assert len(prof.regions) >= 2
    assert np.isfinite(prof.p_lcl_pa)

    fp = scan_fixed_point_curve(
        sst=float(multi["sst_k"]),
        msl=float(multi["msl_pa"]),
        env=env,
        options=PotentialIntensityOptions(),
        thermo=EMANUEL_THERMO,
        n_points=180,
    )
    assert isinstance(fp, FixedPointScanCurves)
    assert len(fp.jump_indices) >= 1
    assert len(fp.branches) >= 2
    j0 = int(fp.jump_indices[0])
    assert abs(fp.f_pa[j0] - fp.f_pa[j0 - 1]) > 40.0

    # 2. Ambiguous outflow tie also bisects its upward jump cleanly
    amb = by_id["synthetic_moist_mbl_outflow_ambiguous"]
    env_a, code_a = prepare_sounding(
        _arr(amb["p_pa"]),
        _arr(amb["t_k"]),
        _arr(amb["humidity"]),
        5000.0,
        False,
        False,
        EMANUEL_THERMO,
        np.empty(0, dtype=np.float64),
        False,
    )
    assert code_a == 0
    fp_a = scan_fixed_point_curve(
        sst=float(amb["sst_k"]),
        msl=float(amb["msl_pa"]),
        env=env_a,
        options=PotentialIntensityOptions(**amb["options"]),
        thermo=EMANUEL_THERMO,
        n_points=160,
    )
    assert fp_a is not None
    assert len(fp_a.jump_indices) >= 1
    assert len(fp_a.branches) >= 2


def test_plot_sounding_validation_errors() -> None:
    pytest.importorskip("matplotlib")
    from tcpyPI.plotting import plot_sounding

    p = np.array([100000.0, 85000.0, 50000.0, 20000.0])
    t = np.array([300.0, 290.0, 265.0, 220.0])
    r = np.array([0.018, 0.010, 0.002, 1e-4])

    with pytest.raises(ValueError, match="exactly one"):
        plot_sounding(sst=302.0, msl=101000.0, p=p, t=t)
    with pytest.raises(ValueError, match="exactly one"):
        plot_sounding(sst=302.0, msl=101000.0, p=p, t=t, mixing_ratio=r, specific_humidity=r)


@pytest.mark.parametrize(
    "entry_id",
    [
        "era5_classic_deep_tropics_2013",
        "era5_bimodal_capped_plume_2013",
        "era5_zero_pi_subcritical_oman_upwelling_2020",
        "era5_natural_50hpa_top_truncated_june_2013",
        "synthetic_moist_mbl_outflow_ambiguous",
        "era5_multiroot_hawaii_feb_1995",
        "era5_multiroot_philippine_sea_oct_2013",
        "era5_missing_sst_land_and_neg_q",
        "igra2_missing_upper_humidity_hygrometer_cutoff",
        "era5_unphysical_negative_q_1995",
        "emanuel1995_impact_ocean_hypercane",
    ],
)
def test_plot_sounding_renders_across_regimes(entry_id: str) -> None:
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from tcpyPI.plotting import plot_sounding

    ent = _load_corpus_by_id()[entry_id]
    sst = np.nan if ent["sst_k"] is None else float(ent["sst_k"])
    msl = np.nan if ent["msl_pa"] is None else float(ent["msl_pa"])
    p = _arr(ent["p_pa"])
    t = _arr(ent["t_k"])
    h = _arr(ent["humidity"])
    kw = {ent["humidity_kind"]: h}

    fig = plot_sounding(
        sst=sst,
        msl=msl,
        p=p,
        t=t,
        options=PotentialIntensityOptions(**ent.get("options", {})),
        title=ent["title"],
        subtitle=ent["empirical_frequency"],
        **kw,
    )
    try:
        assert len(fig.axes) >= 5  # Skew-T, Buoyancy, Work, W_c, F_c
        header_texts = [txt.get_text() for txt in fig.texts]
        expected_enum = PotentialIntensityStatus(ent["expected_status"])
        assert any(s == expected_enum.name for s in header_texts)
        assert not any(
            "PIStatus." in s or "PotentialIntensityStatus." in s or f"{expected_enum.name} (" in s
            for s in header_texts
        )
    finally:
        plt.close(fig)


def test_plot_sounding_treats_masked_entries_as_missing() -> None:
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.text import Text

    from tcpyPI.plotting import plot_sounding

    ent = _load_corpus_by_id()["era5_classic_deep_tropics_2013"]
    column = {"msl": float(ent["msl_pa"]), "p": _arr(ent["p_pa"]), "t": _arr(ent["t_k"])}
    column["specific_humidity"] = _arr(ent["humidity"])
    texts = []
    for sst in (np.ma.array(float(ent["sst_k"]), mask=True), np.nan):
        fig = plot_sounding(sst=sst, **column)
        try:
            texts.append(sorted(t.get_text() for t in fig.findobj(Text)))
        finally:
            plt.close(fig)
    assert texts[0] == texts[1]
    assert any("MISSING_SST" in text for text in texts[0])


@pytest.mark.parametrize(
    "change",
    ["p_inf", "p_minus_inf", "p_negative", "p_all_nan", "msl_zero", "msl_negative"],
)
def test_plot_sounding_draws_unphysical_pressures_without_warnings(change: str) -> None:
    """The figure of a rejected column is still drawn: no crash and no NumPy warning."""
    import warnings

    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.text import Text

    from tcpyPI.plotting import plot_sounding

    ent = _load_corpus_by_id()["era5_classic_deep_tropics_2013"]
    column = {"sst": float(ent["sst_k"]), "msl": float(ent["msl_pa"]), "p": _arr(ent["p_pa"])}
    column.update(t=_arr(ent["t_k"]), specific_humidity=_arr(ent["humidity"]))
    if change.startswith("p_"):
        values = {"p_inf": np.inf, "p_minus_inf": -np.inf, "p_negative": -100.0}
        if change == "p_all_nan":
            column["p"] = np.full_like(column["p"], np.nan)
        else:
            column["p"][5] = values[change]
    else:
        column["msl"] = 0.0 if change == "msl_zero" else -5.0
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        fig = plot_sounding(**column)
    try:
        texts = [t.get_text() for t in fig.findobj(Text)]
    finally:
        plt.close(fig)
    assert any("UNPHYSICAL_INPUT" in text or "MISSING_PRESSURE" in text for text in texts)


def test_plot_sounding_rejects_more_than_one_column() -> None:
    pytest.importorskip("matplotlib")
    from tcpyPI.plotting import plot_sounding

    ent = _load_corpus_by_id()["era5_classic_deep_tropics_2013"]
    two = {k: np.tile(_arr(ent[src]), (2, 1)) for k, src in (("p", "p_pa"), ("t", "t_k"))}
    two["specific_humidity"] = np.tile(_arr(ent["humidity"]), (2, 1))
    with pytest.raises(ValueError, match="one column"):
        plot_sounding(sst=float(ent["sst_k"]), msl=float(ent["msl_pa"]), **two)


@pytest.mark.parametrize("ck_cd", [4.47, 4.48, 4.5])
def test_plot_sounding_marks_the_reported_outflow_at_a_jump(ck_cd: float) -> None:
    """At an outflow jump the filled markers sit on the outflow of the reported state."""
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import to_hex

    from tcpyPI.plotting import plot_sounding

    ent = _load_corpus_by_id()["synthetic_moist_mbl_outflow_ambiguous"]
    column = {
        "sst": float(ent["sst_k"]),
        "msl": float(ent["msl_pa"]),
        "p": _arr(ent["p_pa"]),
        "t": _arr(ent["t_k"]),
        "mixing_ratio": _arr(ent["humidity"]),
        "options": PotentialIntensityOptions(ck_cd=ck_cd),
    }
    res = tcpyPI.potential_intensity(**column)
    assert res.status == PotentialIntensityStatus.OK_OUTFLOW_AMBIGUOUS
    fig = plot_sounding(**column)
    try:
        markers = [
            line
            for ax in fig.axes
            for line in ax.get_lines()
            if line.get_marker() == "o" and line.get_markersize() == 6.0 and line.get_zorder() == 7
        ]
        filled = [m for m in markers if to_hex(m.get_markerfacecolor()) != "#ffffff"]
        hollow = [m for m in markers if to_hex(m.get_markerfacecolor()) == "#ffffff"]
        assert len(filled) == 2 and len(hollow) == 2  # buoyancy and work panels
        for marker in filled:
            assert float(marker.get_ydata()[0]) == pytest.approx(res.p_outflow / 100.0, rel=1e-6)
        labels = [str(m.get_label()) for m in filled]
        assert sum(label.startswith("CAPE* = ") for label in labels) == 1
    finally:
        plt.close(fig)


def test_plot_sounding_marks_no_outflow_for_a_report_without_one(monkeypatch) -> None:
    """A reported state without buoyancy leaves every candidate of the trace hollow."""
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    import dataclasses

    import matplotlib.pyplot as plt
    from matplotlib.colors import to_hex

    import tcpyPI.plotting as plotting

    ent = _load_corpus_by_id()["synthetic_moist_mbl_outflow_ambiguous"]
    column = {
        "sst": float(ent["sst_k"]),
        "msl": float(ent["msl_pa"]),
        "p": _arr(ent["p_pa"]),
        "t": _arr(ent["t_k"]),
        "mixing_ratio": _arr(ent["humidity"]),
        "options": PotentialIntensityOptions(ck_cd=4.5),
    }
    mark = plotting._mark_reported_outflow
    seen = []

    def without_outflow(prof, res):
        out = mark(prof, dataclasses.replace(res, p_outflow=math.nan, t_outflow=math.nan))
        seen.append((prof, out))
        return out

    monkeypatch.setattr(plotting, "_mark_reported_outflow", without_outflow)
    fig = plotting.plot_sounding(**column)
    try:
        traced, marked = seen[0]
        assert sum(c.is_selected for c in traced.candidates) == 1
        assert len(marked.candidates) == len(traced.candidates) == 2
        assert not any(c.is_selected for c in marked.candidates)
        assert math.isnan(marked.p_outflow_pa) and marked.cape_j_kg == 0.0
        markers = [
            line
            for ax in fig.axes
            for line in ax.get_lines()
            if line.get_marker() == "o" and line.get_markersize() == 6.0 and line.get_zorder() == 7
        ]
        assert len(markers) == 4  # two candidates in the buoyancy and work panels
        assert all(to_hex(m.get_markerfacecolor()) == "#ffffff" for m in markers)
    finally:
        plt.close(fig)


def test_plot_sounding_pint_quantities() -> None:
    matplotlib = pytest.importorskip("matplotlib")
    pint = pytest.importorskip("pint")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from tcpyPI.plotting import plot_sounding

    ureg = pint.UnitRegistry()
    ent = _load_corpus_by_id()["era5_classic_deep_tropics_2013"]
    fig = plot_sounding(
        sst=ureg.Quantity(float(ent["sst_k"]) - 273.15, "degC"),
        msl=(float(ent["msl_pa"]) / 100.0) * ureg.hPa,
        p=(_arr(ent["p_pa"]) / 100.0) * ureg.hPa,
        t=ureg.Quantity(_arr(ent["t_k"]) - 273.15, "degC"),
        specific_humidity=(_arr(ent["humidity"]) * 1000.0) * (ureg.gram / ureg.kilogram),
    )
    try:
        assert len(fig.axes) >= 5
    finally:
        plt.close(fig)


def test_plotting_curves_and_selected_candidates_match_solver() -> None:
    """Verify parcel work curve, selected candidate, and fixed-point branches match the solver."""
    from fixtures import SOUNDING_FIXTURES
    from tcpyPI._column import ColumnContext, _eval_ctx_residual, compute_p_floor
    from tcpyPI.parcel import lift_parcel_prepared
    from tcpyPI.thermodynamics import vapor_pressure

    # 1. Coarse subsampled sounding (example[::8]): plotted work at p_outflow == CAPE*!
    fx = SOUNDING_FIXTURES["example"]
    env_coarse, err_c = prepare_sounding(
        fx.p[::8],
        fx.t[::8],
        fx.r[::8],
        5000.0,
        False,
        False,
        EMANUEL_THERMO,
        np.empty(0, dtype=np.float64),
        False,
    )
    assert err_c == 0
    es_fx = saturation_vapor_pressure(fx.sst, EMANUEL_THERMO)
    rp_fx = mixing_ratio(es_fx, fx.msl, EMANUEL_THERMO)
    asc_coarse = lift_parcel_prepared(fx.sst, rp_fx, fx.msl, env_coarse, False, EMANUEL_THERMO)
    prof_coarse = trace_parcel_profile(
        t_parcel=fx.sst,
        r_parcel=rp_fx,
        p_parcel=fx.msl,
        env=env_coarse,
    )
    sel_cands_coarse = [c for c in prof_coarse.candidates if c.is_selected]
    assert len(sel_cands_coarse) == 1
    sel_c = sel_cands_coarse[0]
    assert np.isclose(sel_c.work_j_kg, asc_coarse.cape, rtol=1e-12, atol=1e-10)
    assert np.isclose(prof_coarse.work_j_kg[-1], asc_coarse.cape, rtol=1e-12, atol=1e-10)

    # 2. All buoyant corpus entries: selected candidate AND curve at p_outflow match solver!
    for ent in _load_corpus_by_id().values():
        if ent["expected_status"] >= 10 or ent["sst_k"] is None:
            continue
        sst = float(ent["sst_k"])
        msl = float(ent["msl_pa"])
        opts = PotentialIntensityOptions(**ent.get("options", {}))
        kopts = opts._to_kernel_options()
        p = _arr(ent["p_pa"])
        t = _arr(ent["t_k"])
        h = _arr(ent["humidity"])
        r = h / (1.0 - h) if ent["humidity_kind"] == "specific_humidity" else h
        env, code = prepare_sounding(
            p,
            t,
            r,
            kopts.p_top,
            kopts.skip_subsurface_nans,
            kopts.zero_missing_upper_humidity,
            EMANUEL_THERMO,
            np.empty(0, dtype=np.float64),
            False,
        )
        if code != 0:
            continue
        p_launch = min(msl, float(env.p[0]))
        es = saturation_vapor_pressure(sst, EMANUEL_THERMO)
        rp = mixing_ratio(es, p_launch, EMANUEL_THERMO)
        asc = lift_parcel_prepared(sst, rp, p_launch, env, kopts.pseudo_adiabatic, EMANUEL_THERMO)
        prof = trace_parcel_profile(
            t_parcel=sst,
            r_parcel=rp,
            p_parcel=p_launch,
            env=env,
            pseudo_adiabatic=kopts.pseudo_adiabatic,
            thermo=EMANUEL_THERMO,
        )
        if asc.cape > 0.0:
            sel_cands = [c for c in prof.candidates if c.is_selected]
            assert len(sel_cands) == 1, ent["id"]
            cand = sel_cands[0]
            assert np.isclose(cand.work_j_kg, asc.cape, rtol=1e-12, atol=1e-10), ent["id"]
            assert np.isclose(cand.p_lnb_pa, asc.p_outflow, rtol=1e-11, atol=1e-8), ent["id"]
            assert np.isclose(cand.t_outflow_k, asc.t_outflow, rtol=1e-12, atol=1e-10), ent["id"]
            # Running work curve evaluated at p_outflow must equal CAPE*!
            w_at_out = float(np.interp(asc.p_outflow, prof.p_pa[::-1], prof.work_j_kg[::-1]))
            assert np.isclose(w_at_out, asc.cape, rtol=1e-11, atol=1e-8), ent["id"]

    # 3. Fixed-point scan residual matches solver residual point-by-point
    multi = _load_corpus_by_id()["era5_multiroot_hawaii_feb_1995"]
    p_m = _arr(multi["p_pa"])
    t_m = _arr(multi["t_k"])
    q_m = _arr(multi["humidity"])
    r_m = q_m / (1.0 - q_m)
    env_m, _ = prepare_sounding(
        p_m, t_m, r_m, 5000.0, False, False, EMANUEL_THERMO, np.empty(0, dtype=np.float64), False
    )
    opts_m = PotentialIntensityOptions()
    kopts_m = opts_m._to_kernel_options()
    fp = scan_fixed_point_curve(
        sst=float(multi["sst_k"]),
        msl=float(multi["msl_pa"]),
        env=env_m,
        options=opts_m,
        thermo=EMANUEL_THERMO,
        n_points=60,
    )
    assert fp is not None
    es_m = saturation_vapor_pressure(float(multi["sst_k"]), EMANUEL_THERMO)
    ev_m = vapor_pressure(float(env_m.R[0]), float(multi["msl_pa"]), EMANUEL_THERMO)
    camb_m = lift_parcel_prepared(
        float(env_m.T[0]), float(env_m.R[0]), float(env_m.p[0]), env_m, False, EMANUEL_THERMO
    ).cape
    ctx_m = ColumnContext(
        sst=float(multi["sst_k"]),
        es_sst=es_m,
        ev_surface=ev_m,
        env=env_m,
        cape_ambient=camb_m,
        p_msl=float(multi["msl_pa"]),
        p_floor=compute_p_floor(es_m, ev_m, env_m, kopts_m.p_rmw_min),
        opts=kopts_m,
        thermo=EMANUEL_THERMO,
    )
    for pv, fv in zip(fp.p_rmw_pa, fp.f_pa, strict=True):
        f_ref, _ = _eval_ctx_residual(float(pv), ctx_m)
        assert np.isclose(fv, f_ref, rtol=1e-12, atol=1e-11)


def test_plot_sounding_includes_deep_stratospheric_outflow_and_accepts_fig() -> None:
    """Deep 0.5 hPa sounding with 0.779 hPa outflow is never clipped at 38 hPa."""
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from tcpyPI.plotting import plot_sounding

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

    ext_fig = plt.figure(figsize=(18.0, 10.0))
    try:
        fig_ret = plot_sounding(
            sst=310.0,
            msl=101_000.0,
            p=p_deep,
            t=t_deep,
            mixing_ratio=r_deep,
            options=PotentialIntensityOptions(ck_cd=1.033, pseudo_adiabatic=True, p_top=50.0),
            fig=ext_fig,
        )
        assert fig_ret is ext_fig
        # First three axes are Skew-T, Buoyancy, and Running Work (all inverted pressure in hPa)
        for ax in ext_fig.axes[:3]:
            y_bot, y_top = ax.get_ylim()
            assert y_top < 0.779 < y_bot
        header_texts = [txt.get_text() for txt in ext_fig.texts]
        assert any(s == "OK_MULTIPLE_EQUILIBRIA" for s in header_texts)
        assert not any(
            "PIStatus." in s or "PotentialIntensityStatus." in s or "OK_MULTIPLE_EQUILIBRIA (" in s
            for s in header_texts
        )
        sol_lines = [s for s in header_texts if s.startswith("Solution ")]
        assert len(sol_lines) == 2
        assert all("|F| =" in s for s in sol_lines)
    finally:
        plt.close(ext_fig)
