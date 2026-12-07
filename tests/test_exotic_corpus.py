"""Offline and opt-in live-download verification of the tcpyPI exotic soundings corpus.

By default in ``pytest``, all offline reproduction, ``PotentialIntensityStatus`` coverage,
concurrent-flag precedence, and perturbation-stability checks run automatically while live
network downloads are skipped.

To run live upstream verification against Google Cloud ARCO-ERA5 Zarr (via ``open_arco_era5``)
and NOAA NCEI IGRA v2 (via ``requests``):
    pytest --run-download tests/test_exotic_corpus.py
or directly as a standalone script:
    python tests/test_exotic_corpus.py --verify-download
"""

from __future__ import annotations

import argparse
import io
import json
import math
import zipfile
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from tcpyPI import (
    EMANUEL_THERMO,
    ParcelStatus,
    PotentialIntensityOptions,
    PotentialIntensityStatus,
    potential_intensity,
)
from tcpyPI._batch import _parcel_failure_to_status
from tcpyPI.thermodynamics import saturation_vapor_pressure

CORPUS_PATH = Path(__file__).parent / "data" / "exotic_soundings.json"


def _load_corpus() -> dict[str, Any]:
    return json.loads(CORPUS_PATH.read_text(encoding="utf-8"))


def _CORPUS_ENTRIES() -> list[dict[str, Any]]:
    if not CORPUS_PATH.exists():
        return []
    return _load_corpus()["entries"]


def _to_arr(vals: list[float | None]) -> np.ndarray:
    return np.array([np.nan if v is None else float(v) for v in vals], dtype=np.float64)


def _eval_entry(entry: dict[str, Any], override_options: dict[str, Any] | None = None) -> Any:
    sst = np.nan if entry["sst_k"] is None else float(entry["sst_k"])
    msl = np.nan if entry["msl_pa"] is None else float(entry["msl_pa"])
    p = _to_arr(entry["p_pa"])
    t = _to_arr(entry["t_k"])
    h = _to_arr(entry["humidity"])
    opts_dict = {**entry.get("options", {}), **(override_options or {})}
    opts = PotentialIntensityOptions(**opts_dict)
    kw = {entry["humidity_kind"]: h}
    return potential_intensity(sst=sst, msl=msl, p=p, t=t, options=opts, diagnostics=True, **kw)


def _parse_igra2_sounding(
    lines: list[str], target_header: str, include_non_pressure_levels: bool
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Extract one radiosonde profile from a NOAA IGRA v2 station text file."""
    idx = 0
    while idx < len(lines):
        hdr = lines[idx]
        if not hdr.startswith("#"):
            idx += 1
            continue
        numlev = int(hdr[32:36])
        idx += 1
        body = lines[idx : idx + numlev]
        idx += numlev
        if hdr.strip() != target_header.strip():
            continue

        dedup_p: list[float] = []
        dedup_t: list[float] = []
        dedup_r: list[float] = []
        last_fin_p = math.inf
        for row in body:
            if not include_non_pressure_levels and int(row[0:1]) == 3:
                continue
            pres, temp, rh, dpdp = int(row[9:15]), int(row[22:27]), int(row[28:33]), int(row[34:39])
            pv = math.nan if pres < 0 else float(pres)
            tv = math.nan if temp <= -8888 else 273.15 + 0.1 * temp
            if math.isfinite(pv) and math.isfinite(tv) and dpdp > -8888:
                td_k = tv - 0.1 * dpdp
                es_td = float(saturation_vapor_pressure(td_k, EMANUEL_THERMO))
                rv = float(EMANUEL_THERMO.eps * es_td / (pv - es_td)) if es_td < pv else math.nan
            elif math.isfinite(pv) and math.isfinite(tv) and rh > -8888:
                es_t = float(saturation_vapor_pressure(tv, EMANUEL_THERMO))
                ev = (0.001 * rh) * es_t
                rv = float(EMANUEL_THERMO.eps * ev / (pv - ev)) if ev < pv else math.nan
            else:
                rv = math.nan
            if math.isfinite(pv):
                if pv >= last_fin_p:
                    continue
                last_fin_p = pv
            dedup_p.append(pv)
            dedup_t.append(tv)
            dedup_r.append(rv)
        return (
            np.asarray(dedup_p, dtype=np.float64),
            np.asarray(dedup_t, dtype=np.float64),
            np.asarray(dedup_r, dtype=np.float64),
        )
    raise KeyError(f"IGRA2 sounding header not found: {target_header!r}")


# ---------------------------------------------------------------------------
# Default Offline Tests
# ---------------------------------------------------------------------------


def test_corpus_survey_metadata_and_schema() -> None:
    from tcpyPI.xarray import ARCO_ERA5_ZARR_URL

    corpus = _load_corpus()
    meta = corpus["survey_metadata"]
    arco_meta = meta["arco_era5_survey"]
    igra_meta = meta["noaa_igra2_survey"]
    assert arco_meta["snapshots_scanned"] > 0
    assert arco_meta["total_columns_scanned"] == (
        arco_meta["ocean_columns_scanned"] + arco_meta["land_or_sea_ice_columns"]
    )
    assert igra_meta["min_year"] == 1995
    assert igra_meta["max_year"] == 2025
    assert igra_meta["total_soundings_scanned"] == 88_069
    assert (
        sum(a["profiles_1995_2025"] for a in igra_meta["station_archives"].values())
        == igra_meta["total_soundings_scanned"]
    )

    entries = corpus["entries"]
    assert len(entries) >= 30
    seen_ids: set[str] = set()
    igra_station_codes = {
        s.split()[0]
        for s in (igra_meta["stations_scanned"] + igra_meta.get("additional_targeted_stations", []))
    }
    for ent in entries:
        assert ent["id"] not in seen_ids, f"Duplicate corpus id: {ent['id']}"
        seen_ids.add(ent["id"])
        assert ent["humidity_kind"] in ("specific_humidity", "mixing_ratio")
        assert len(ent["p_pa"]) == len(ent["t_k"]) == len(ent["humidity"])
        assert "empirical_frequency" in ent and ent["empirical_frequency"]
        prov = ent["provenance"]
        assert "source" in prov
        if prov["source"] == "ARCO-ERA5":
            assert prov["zarr_url"] == ARCO_ERA5_ZARR_URL
        elif prov["source"] == "NOAA-IGRA-v2":
            assert prov["station_id"] in igra_station_codes
            assert prov.get("sst_source") == "assumed_climatology"


def test_corpus_covers_all_status_codes_and_concurrent_combinations() -> None:
    corpus = _load_corpus()
    entries = corpus["entries"]
    by_id = {e["id"]: e for e in entries}
    covered_codes = {int(e["expected_status"]) for e in entries}

    expected_corpus_codes = {
        int(PotentialIntensityStatus.OK),
        int(PotentialIntensityStatus.ZERO_NO_BUOYANCY),
        int(PotentialIntensityStatus.ZERO_SUBCRITICAL),
        int(PotentialIntensityStatus.OK_TOP_TRUNCATED),
        int(PotentialIntensityStatus.OK_OUTFLOW_AMBIGUOUS),
        int(PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA),
        int(PotentialIntensityStatus.MISSING_SST),
        int(PotentialIntensityStatus.COLD_SST),
        int(PotentialIntensityStatus.MISSING_PRESSURE),
        int(PotentialIntensityStatus.MISSING_TEMPERATURE),
        int(PotentialIntensityStatus.MISSING_SURFACE_HUMIDITY),
        int(PotentialIntensityStatus.MISSING_HUMIDITY),
        int(PotentialIntensityStatus.UNPHYSICAL_INPUT),
        int(PotentialIntensityStatus.HYPERCANE_NO_EQUILIBRIUM),
    }
    assert expected_corpus_codes.issubset(covered_codes)

    # Defensive guard SOLVER_NONCONVERGENCE (32) has 0 / 62.3M real-world occurrences;
    # verify ParcelStatus.SOLVER_NONCONVERGENCE maps to PotentialIntensityStatus (32).
    assert _parcel_failure_to_status(int(ParcelStatus.SOLVER_NONCONVERGENCE)) == int(
        PotentialIntensityStatus.SOLVER_NONCONVERGENCE
    )
    assert int(PotentialIntensityStatus.SOLVER_NONCONVERGENCE) == 32

    # Concurrent flag precedence & option-rescue transitions on real-world corpus soundings:
    # 1) 10 beats 24 on land; supplying finite SST reveals 24
    land_neg = by_id["era5_missing_sst_land_and_neg_q"]
    assert int(_eval_entry(land_neg).status) == int(PotentialIntensityStatus.MISSING_SST)
    res_land_with_sst = potential_intensity(
        sst=300.0,
        msl=float(land_neg["msl_pa"]),
        p=_to_arr(land_neg["p_pa"]),
        t=_to_arr(land_neg["t_k"]),
        specific_humidity=_to_arr(land_neg["humidity"]),
    )
    assert int(res_land_with_sst.status) == int(PotentialIntensityStatus.UNPHYSICAL_INPUT)

    # 2) 11 beats 24 when sst_min=278.15; removing sst_min reveals 24
    cold_neg = by_id["era5_concurrent_cold_sst_beats_neg_q"]
    assert int(_eval_entry(cold_neg).status) == int(PotentialIntensityStatus.COLD_SST)
    assert int(_eval_entry(cold_neg, {"sst_min": None}).status) == int(
        PotentialIntensityStatus.UNPHYSICAL_INPUT
    )

    # 3) Choice A1: negative q in 200-50 hPa is ignored at p_top=200 hPa (0), rejected at 50 hPa
    a1_ent = by_id["era5_concurrent_neg_q_above_p_top_ignored_a1"]
    assert int(_eval_entry(a1_ent).status) == int(PotentialIntensityStatus.OK)
    assert int(_eval_entry(a1_ent, {"p_top": 5000.0}).status) == int(
        PotentialIntensityStatus.UNPHYSICAL_INPUT
    )

    # 4) OK_TOP_TRUNCATED (3) beats OK_MULTIPLE_EQUILIBRIA (5) when the returned deep root hits
    #    ptop, while diagnostics.multiple_equilibria remains True; status-5 entries have true roots!
    m_top = by_id["era5_concurrent_top_truncated_and_multiroot"]
    res_m_top_lower = _eval_entry(m_top, {"equilibrium": "lower"})
    res_m_top_upper = _eval_entry(m_top, {"equilibrium": "upper"})
    assert int(res_m_top_lower.status) == int(PotentialIntensityStatus.OK_TOP_TRUNCATED)
    assert res_m_top_lower.diagnostics.multiple_equilibria is True
    assert int(res_m_top_upper.status) == int(PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA)
    assert res_m_top_upper.diagnostics.multiple_equilibria is True

    wide_ent = by_id["synthetic_wide_bistable_cin_barrier"]
    ru_wide = _eval_entry(wide_ent, {"equilibrium": "upper"})
    rl_wide = _eval_entry(wide_ent, {"equilibrium": "lower"})
    assert rl_wide.vmax > 2.5 * ru_wide.vmax
    assert abs(rl_wide.diagnostics.residual) <= 1e-8

    for m_ent in [
        e
        for e in entries
        if e["expected_status"] == int(PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA)
    ]:
        ru = _eval_entry(m_ent, {"equilibrium": "upper"})
        rl = _eval_entry(m_ent, {"equilibrium": "lower"})
        assert int(ru.status) == int(PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA)
        assert int(rl.status) == int(PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA)
        assert ru.diagnostics.multiple_equilibria is True
        assert rl.diagnostics.multiple_equilibria is True
        assert abs(ru.diagnostics.residual) <= 1e-8
        assert abs(rl.diagnostics.residual) <= 1e-8
        assert rl.vmax > ru.vmax + 0.5
        assert rl.pmin < ru.pmin - 50.0

    # 5) IGRA2 rescues and Choice D1 surface-humidity rejection
    sub_nan = by_id["igra2_subsurface_nan_default_reject"]
    assert int(_eval_entry(sub_nan).status) == int(PotentialIntensityStatus.MISSING_TEMPERATURE)
    assert int(
        _eval_entry(sub_nan, {"subsurface_nans": "skip", "missing_upper_humidity": "zero"}).status
    ) == int(PotentialIntensityStatus.OK)

    hygro = by_id["igra2_missing_upper_humidity_hygrometer_cutoff"]
    assert int(_eval_entry(hygro).status) == int(PotentialIntensityStatus.MISSING_HUMIDITY)
    assert int(_eval_entry(hygro, {"missing_upper_humidity": "zero"}).status) == int(
        PotentialIntensityStatus.OK
    )

    burst_hum = by_id["igra2_concurrent_missing_hum_and_top_truncated"]
    assert int(_eval_entry(burst_hum).status) == int(PotentialIntensityStatus.MISSING_HUMIDITY)
    assert int(_eval_entry(burst_hum, {"missing_upper_humidity": "zero"}).status) == int(
        PotentialIntensityStatus.OK_TOP_TRUNCATED
    )

    surf_d1 = by_id["igra2_missing_surface_humidity_d1"]
    assert int(_eval_entry(surf_d1, {"missing_upper_humidity": "zero"}).status) == int(
        PotentialIntensityStatus.MISSING_SURFACE_HUMIDITY
    )


def test_survey_bimodal_plume_counter_and_igra_year_bounds(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """Verify survey bimodal counter, dimension-name coords, CLI cache, and IGRA year bounds."""
    import os
    import subprocess
    import sys

    repo_root = Path(__file__).resolve().parent.parent
    if str(repo_root) not in sys.path:
        sys.path.insert(0, str(repo_root))
    from tools.survey_exotic_soundings import (
        _iter_igra2_profiles,
        survey_arco_era5,
    )

    from tcpyPI._survey import count_positive_outflow_candidates

    by_id = {e["id"]: e for e in _CORPUS_ENTRIES()}
    unimodal = by_id["era5_classic_deep_tropics_2013"]
    bimodal_cap = by_id["era5_bimodal_capped_plume_2013"]
    bimodal_deep = by_id["era5_bimodal_deep_plume_2020"]

    def _entry_candidates(ent: dict[str, Any]) -> int:
        res = _eval_entry(ent)
        assert int(res.status) == int(PotentialIntensityStatus.OK)
        p_arr = _to_arr(ent["p_pa"])
        t_arr = _to_arr(ent["t_k"])
        q_arr = _to_arr(ent["humidity"])
        r_arr = q_arr / (1.0 - q_arr)
        return int(
            count_positive_outflow_candidates(
                float(ent["sst_k"]),
                float(res.diagnostics.p_rmw),
                p_arr,
                t_arr,
                r_arr,
            )
        )

    assert _entry_candidates(unimodal) == 1
    assert _entry_candidates(bimodal_cap) >= 2
    assert _entry_candidates(bimodal_deep) >= 2

    # Bound check on _iter_igra2_profiles: exclude <1995 and >2025 by default
    sample_rows = (
        "20 -9999  100000 -9999   260   800    30 -9999 -9999\n"
        "10 -9999   50000 -9999   -50   500    80 -9999 -9999\n"
    )
    sample_igra = (
        "#FMM00091334 1994 12 31 12 1200    2 ncdc6301 ncdc6301   74500  1518333\n"
        + sample_rows
        + "#FMM00091334 1995 01 01 00 0000    2 ncdc6301 ncdc6301   74500  1518333\n"
        + sample_rows
        + "#FMM00091334 2025 12 31 12 1200    2 ncdc6301 ncdc6301   74500  1518333\n"
        + sample_rows
        + "#FMM00091334 2026 01 01 00 0000    2 ncdc6301 ncdc6301   74500  1518333\n"
        + sample_rows
    )
    bounded = _iter_igra2_profiles(sample_igra)
    assert [int(h[13:17]) for h, _, _, _ in bounded] == [1995, 2025]

    xr = pytest.importorskip("xarray")
    cols = [unimodal, bimodal_cap, bimodal_deep]
    p_hpa = (_to_arr(unimodal["p_pa"]) / 100.0)[::-1]
    t_3d = np.stack([_to_arr(c["t_k"])[::-1] for c in cols], axis=-1)[:, :, None]
    q_3d = np.stack([_to_arr(c["humidity"])[::-1] for c in cols], axis=-1)[:, :, None]
    sst_2d = np.array([[float(c["sst_k"])] for c in cols], dtype=np.float64)
    msl_2d = np.array([[float(c["msl_pa"])] for c in cols], dtype=np.float64)

    def _fake_zarr(store: Any, **kwargs: Any) -> Any:
        return xr.Dataset(
            {
                "sea_surface_temperature": (
                    ("time", "latitude", "longitude"),
                    sst_2d[None, :, :],
                    {"units": "K"},
                ),
                "mean_sea_level_pressure": (
                    ("time", "latitude", "longitude"),
                    msl_2d[None, :, :],
                    {"units": "Pa"},
                ),
                "temperature": (
                    ("time", "level", "latitude", "longitude"),
                    t_3d[None, :, :, :],
                    {"units": "K"},
                ),
                "specific_humidity": (
                    ("time", "level", "latitude", "longitude"),
                    q_3d[None, :, :, :],
                    {"units": "kg/kg"},
                ),
            },
            coords={
                "time": np.array(["2020-01-15T12:00:00"], dtype="datetime64[ns]"),
                "level": ("level", p_hpa, {"units": "hPa"}),
                "latitude": [30.0, 20.0, 10.0],
                "longitude": [130.0],
            },
        )

    monkeypatch.setattr(xr, "open_zarr", _fake_zarr)
    summary = survey_arco_era5(["2020-01-15T12:00:00"], store="memory://test")
    assert summary["ok_columns"] == 3
    assert summary["ok_bimodal_plume_columns"] == 2
    assert summary["ok_bimodal_plume_fraction"] == pytest.approx(2.0 / 3.0)

    # Transposed (longitude, latitude) vs (latitude, longitude) Zarr stores MUST report
    # identical candidate (lat, lon) coordinates (Astra R7 #5)!
    hw = by_id["era5_multiroot_hawaii_feb_1995"]
    lats_2 = np.array([19.5, 25.0], dtype=np.float64)
    lons_2 = np.array([203.0, 210.0], dtype=np.float64)
    sst_grid = np.array(
        [
            [float(hw["sst_k"]), float(unimodal["sst_k"])],
            [float(unimodal["sst_k"]), float(unimodal["sst_k"])],
        ]
    )
    msl_grid = np.array(
        [
            [float(hw["msl_pa"]), float(unimodal["msl_pa"])],
            [float(unimodal["msl_pa"]), float(unimodal["msl_pa"])],
        ]
    )
    t_grid = np.broadcast_to(_to_arr(unimodal["t_k"])[::-1][:, None, None], (37, 2, 2)).copy()
    q_grid = np.broadcast_to(_to_arr(unimodal["humidity"])[::-1][:, None, None], (37, 2, 2)).copy()
    t_grid[:, 0, 0] = _to_arr(hw["t_k"])[::-1]
    q_grid[:, 0, 0] = _to_arr(hw["humidity"])[::-1]

    ds_latlon = xr.Dataset(
        {
            "sea_surface_temperature": (
                ("time", "latitude", "longitude"),
                sst_grid[None, :, :],
                {"units": "K"},
            ),
            "mean_sea_level_pressure": (
                ("time", "latitude", "longitude"),
                msl_grid[None, :, :],
                {"units": "Pa"},
            ),
            "temperature": (
                ("time", "level", "latitude", "longitude"),
                t_grid[None, :, :, :],
                {"units": "K"},
            ),
            "specific_humidity": (
                ("time", "level", "latitude", "longitude"),
                q_grid[None, :, :, :],
                {"units": "kg/kg"},
            ),
        },
        coords={
            "time": np.array(["1995-02-15T12:00:00"], dtype="datetime64[ns]"),
            "level": ("level", p_hpa, {"units": "hPa"}),
            "latitude": lats_2,
            "longitude": lons_2,
        },
    )
    ds_lonlat = ds_latlon.transpose("time", "level", "longitude", "latitude")

    monkeypatch.setattr(xr, "open_zarr", lambda store, **kw: ds_latlon)
    rep_latlon = survey_arco_era5(["1995-02-15T12:00:00"], store="memory://latlon")
    monkeypatch.setattr(xr, "open_zarr", lambda store, **kw: ds_lonlat)
    rep_lonlat = survey_arco_era5(["1995-02-15T12:00:00"], store="memory://lonlat")
    c_ll = rep_latlon["top_multiple_equilibria_candidates"][0]
    c_tl = rep_lonlat["top_multiple_equilibria_candidates"][0]
    assert (c_ll["lat"], c_ll["lon"]) == (19.5, 203.0)
    assert (c_tl["lat"], c_tl["lon"]) == (19.5, 203.0)
    assert math.isclose(c_ll["delta_vmax_m_s"], c_tl["delta_vmax_m_s"], rel_tol=1e-12)

    # Partial date string selecting multiple hourly slices (Astra R8 #5) must iterate every slice!
    ds_2hr = xr.concat(
        [
            ds_latlon,
            ds_latlon.assign_coords(time=np.array(["1995-02-15T13:00:00"], dtype="datetime64[ns]")),
        ],
        dim="time",
    )
    monkeypatch.setattr(xr, "open_zarr", lambda store, **kw: ds_2hr)
    rep_2hr = survey_arco_era5(["1995-02-15"], store="memory://2hr")
    assert rep_2hr["snapshots_scanned"] == 2
    assert rep_2hr["snapshots_with_multiple_equilibria"] == 2
    assert {c["timestamp_utc"] for c in rep_2hr["top_multiple_equilibria_candidates"]} == {
        "1995-02-15T12:00:00",
        "1995-02-15T13:00:00",
    }

    # Importing tools.survey_exotic_soundings and then running tools/survey_exotic_soundings.py
    # as a CLI script with a shared NUMBA_CACHE_DIR must not fail unpickling 'tools' (Astra R7 #4)!
    pkl_path = tmp_path / "mini_arco.pkl"
    import pickle

    pkl_path.write_bytes(pickle.dumps(ds_latlon))
    shared_nb = tmp_path / "shared_nbcache"
    shared_nb.mkdir()
    sub_env = os.environ.copy()
    sub_env["NUMBA_CACHE_DIR"] = str(shared_nb)
    src_dir = str(repo_root / "src")
    sub_env["PYTHONPATH"] = (
        f"{src_dir}{os.pathsep}{sub_env['PYTHONPATH']}" if "PYTHONPATH" in sub_env else src_dir
    )

    # Step 1: compile via `tools.survey_exotic_soundings` module import path
    subprocess.run(
        [
            sys.executable,
            "-c",
            (
                f"import pickle, pathlib, sys, xarray as xr; "
                f"sys.path.insert(0, {str(repo_root)!r}); "
                f"ds = pickle.loads(pathlib.Path({str(pkl_path)!r}).read_bytes()); "
                "xr.open_zarr = lambda store, **kw: ds; "
                "from tools.survey_exotic_soundings import survey_arco_era5; "
                "r = survey_arco_era5(['1995-02-15T12:00:00'], store='memory://cli'); "
                "assert r['ok_columns'] == 3"
            ),
        ],
        cwd=repo_root,
        env=sub_env,
        check=True,
    )
    # Step 2: run `tools/survey_exotic_soundings.py` directly (sys.path[0] == tools/, NO repo_root!)
    cli_code = (
        "import pathlib, pickle, runpy, sys, xarray as xr; "
        f"sys.path[:] = [p for p in sys.path if p != {str(repo_root)!r}]; "
        f"sys.path.insert(0, {str(repo_root / 'tools')!r}); "
        f"ds = pickle.loads(pathlib.Path({str(pkl_path)!r}).read_bytes()); "
        "xr.open_zarr = lambda store, **kw: ds; "
        f"mod = runpy.run_path({str(repo_root / 'tools' / 'survey_exotic_soundings.py')!r}); "
        "r = mod['survey_arco_era5'](['1995-02-15T12:00:00'], store='memory://cli'); "
        "assert r['ok_columns'] == 3"
    )
    subprocess.run([sys.executable, "-c", cli_code], cwd=tmp_path, env=sub_env, check=True)


@pytest.mark.parametrize("entry", _CORPUS_ENTRIES(), ids=lambda e: e["id"])
def test_corpus_entry_offline_reproduction_and_perturbation_stability(
    entry: dict[str, Any],
) -> None:
    res = _eval_entry(entry)
    assert int(res.status) == entry["expected_status"]

    vr = entry["verified_result"]
    if vr["vmax"] is None:
        assert math.isnan(res.vmax)
    else:
        assert math.isclose(res.vmax, vr["vmax"], rel_tol=1e-6, abs_tol=1e-5)
    if vr["pmin"] is None:
        assert math.isnan(res.pmin)
    else:
        assert math.isclose(res.pmin, vr["pmin"], rel_tol=1e-7, abs_tol=1e-2)

    # Perturbation stability: +-5 mK SST/T, +-4 Pa MSL, +-0.05% humidity must produce 0 flips!
    sst = np.nan if entry["sst_k"] is None else float(entry["sst_k"])
    msl = np.nan if entry["msl_pa"] is None else float(entry["msl_pa"])
    p = _to_arr(entry["p_pa"])
    t = _to_arr(entry["t_k"])
    h = _to_arr(entry["humidity"])
    opts = PotentialIntensityOptions(**entry.get("options", {}))
    hum_kind = entry["humidity_kind"]

    for dsst, dmsl, dt_k, f_hum in [
        (+0.005, 0.0, 0.0, 1.0),
        (-0.005, 0.0, 0.0, 1.0),
        (0.0, +4.0, 0.0, 1.0),
        (0.0, -4.0, 0.0, 1.0),
        (0.0, 0.0, +0.005, 1.0),
        (0.0, 0.0, -0.005, 1.0),
        (0.0, 0.0, 0.0, 1.0005),
        (0.0, 0.0, 0.0, 0.9995),
    ]:
        rp = potential_intensity(
            sst=(sst + dsst) if math.isfinite(sst) else sst,
            msl=(msl + dmsl) if math.isfinite(msl) else msl,
            p=p,
            t=t + dt_k,
            options=opts,
            **{hum_kind: h * f_hum},
        )
        assert int(rp.status) == entry["expected_status"], (
            f"{entry['id']} flipped from {entry['expected_status']} to {int(rp.status)} "
            f"under perturbation {(dsst, dmsl, dt_k, f_hum)}"
        )


# ---------------------------------------------------------------------------
# Opt-In Live Upstream Download Verification (zarr + gcsfs + requests)
# ---------------------------------------------------------------------------


def verify_all_downloads_live(verbose: bool = False) -> int:
    """Verify every download-verifiable corpus entry directly against ARCO-ERA5 Zarr & IGRA v2."""
    import requests

    from tcpyPI.xarray import open_arco_era5

    corpus = _load_corpus()
    entries = [e for e in corpus["entries"] if e["provenance"].get("download_verifiable", False)]
    arco_entries = [e for e in entries if e["provenance"]["source"] == "ARCO-ERA5"]
    igra_entries = [e for e in entries if e["provenance"]["source"] == "NOAA-IGRA-v2"]

    verified_count = 0

    # 1. Verify ARCO-ERA5 entries using open_arco_era5 (zarr + gcsfs)
    if arco_entries:
        ds_arco = open_arco_era5()
        p_raw = np.asarray(ds_arco["level"].values, dtype=np.float64) * 100.0
        flip = p_raw[0] < p_raw[-1]
        p_desc = p_raw[::-1] if flip else p_raw

        by_timestamp: dict[str, list[dict[str, Any]]] = {}
        for ent in arco_entries:
            ts_str = ent["provenance"]["timestamp_utc"].rstrip("Z")
            by_timestamp.setdefault(ts_str, []).append(ent)

        if verbose:
            print(
                f"Opening ARCO-ERA5 via open_arco_era5() across {len(by_timestamp)} timestamps "
                f"for {len(arco_entries)} corpus columns..."
            )

        for ts_str, group in sorted(by_timestamp.items()):
            snap = ds_arco.sel(time=ts_str).load()
            for ent in group:
                prov = ent["provenance"]
                pt = snap.sel(latitude=float(prov["lat"]), longitude=float(prov["lon"]))
                t_vals = np.asarray(pt["temperature"].values, dtype=np.float64)
                q_vals = np.asarray(pt["specific_humidity"].values, dtype=np.float64)
                t_col = t_vals[::-1] if flip else t_vals
                q_col = q_vals[::-1] if flip else q_vals
                msl_up = float(pt["mean_sea_level_pressure"].values)
                sst_up = (
                    float(prov["sst_override_k"])
                    if "sst_override_k" in prov
                    else float(pt["sea_surface_temperature"].values)
                )

                sst_stored = np.nan if ent["sst_k"] is None else float(ent["sst_k"])
                if math.isnan(sst_stored):
                    assert math.isnan(sst_up)
                else:
                    assert math.isclose(sst_up, sst_stored, rel_tol=1e-6, abs_tol=1e-5)
                assert math.isclose(msl_up, float(ent["msl_pa"]), rel_tol=1e-6, abs_tol=1e-3)
                assert np.allclose(p_desc, _to_arr(ent["p_pa"]), rtol=1e-7, atol=1e-5)
                assert np.allclose(t_col, _to_arr(ent["t_k"]), rtol=1e-6, atol=1e-5, equal_nan=True)
                assert np.allclose(
                    q_col, _to_arr(ent["humidity"]), rtol=1e-6, atol=1e-9, equal_nan=True
                )

                res_live = potential_intensity(
                    sst=sst_up,
                    msl=msl_up,
                    p=p_desc,
                    t=t_col,
                    specific_humidity=q_col,
                    options=PotentialIntensityOptions(**ent.get("options", {})),
                )
                assert int(res_live.status) == ent["expected_status"]

                # Also verify the end-to-end xarray pipeline `xr_pi.potential_intensity(pt)`
                # directly on the opened ARCO-ERA5 Dataset (Fable R6 #3)!
                if "sst_override_k" not in prov:
                    from tcpyPI.xarray import potential_intensity as xr_potential_intensity

                    xr_live = xr_potential_intensity(
                        pt, options=PotentialIntensityOptions(**ent.get("options", {}))
                    )
                    assert int(xr_live["status"].values.item()) == ent["expected_status"]
                    assert np.isclose(
                        float(xr_live["vmax"].values.item()),
                        float(res_live.vmax),
                        rtol=1e-13,
                        atol=0.0,
                        equal_nan=True,
                    )
                verified_count += 1
                if verbose:
                    print(f"  [OK ARCO-ERA5]   {ent['id']} -> status={int(res_live.status)}")

    # 2. Verify NOAA IGRA v2 entries using requests + zipfile
    if igra_entries:
        unique_urls = sorted({e["provenance"]["igra2_url"] for e in igra_entries})
        if verbose:
            print(
                f"Downloading {len(unique_urls)} NOAA IGRA v2 station archives for "
                f"{len(igra_entries)} corpus soundings..."
            )
        igra_lines_cache: dict[str, list[str]] = {}
        for url in unique_urls:
            resp = requests.get(url, timeout=90)
            resp.raise_for_status()
            with zipfile.ZipFile(io.BytesIO(resp.content)) as zf:
                igra_lines_cache[url] = (
                    zf.read(zf.namelist()[0]).decode("ascii", errors="replace").splitlines()
                )

        for ent in igra_entries:
            prov = ent["provenance"]
            p_up, t_up, r_up = _parse_igra2_sounding(
                igra_lines_cache[prov["igra2_url"]],
                prov["header"],
                bool(prov.get("include_non_pressure_levels", False)),
            )
            assert np.allclose(p_up, _to_arr(ent["p_pa"]), rtol=1e-7, atol=1e-5, equal_nan=True)
            assert np.allclose(t_up, _to_arr(ent["t_k"]), rtol=1e-6, atol=1e-5, equal_nan=True)
            assert np.allclose(r_up, _to_arr(ent["humidity"]), rtol=1e-6, atol=1e-8, equal_nan=True)

            res_live = potential_intensity(
                sst=float(ent["sst_k"]),
                msl=float(ent["msl_pa"]),
                p=p_up,
                t=t_up,
                mixing_ratio=r_up,
                options=PotentialIntensityOptions(**ent.get("options", {})),
            )
            assert int(res_live.status) == ent["expected_status"]
            verified_count += 1
            if verbose:
                print(f"  [OK NOAA-IGRA2]  {ent['id']} -> status={int(res_live.status)}")

    return verified_count


@pytest.mark.download
def test_corpus_live_upstream_downloads() -> None:
    pytest.importorskip("zarr")
    pytest.importorskip("gcsfs")
    pytest.importorskip("requests")
    n_verified = verify_all_downloads_live(verbose=True)
    assert n_verified >= 30


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Verify exotic_soundings.json offline or via live upstream downloads."
    )
    parser.add_argument(
        "--verify-download",
        action="store_true",
        help="Download upstream ARCO-ERA5 and NOAA IGRA v2 data and verify all corpus entries.",
    )
    args = parser.parse_args()
    if args.verify_download:
        count = verify_all_downloads_live(verbose=True)
        print(
            f"Successfully verified {count} real-world corpus soundings against upstream archives!"
        )
    else:
        for item in _CORPUS_ENTRIES():
            test_corpus_entry_offline_reproduction_and_perturbation_stability(item)
        test_corpus_survey_metadata_and_schema()
        test_corpus_covers_all_status_codes_and_concurrent_combinations()
        print(f"Offline verification passed for all {len(_CORPUS_ENTRIES())} corpus entries.")
