"""Reproducible survey script for ``PotentialIntensityStatus`` empirical rates and exotic soundings.

Scans hourly snapshots from Google Cloud's public ARCO-ERA5 0.25-deg 37-level Zarr v3 archive
(via :func:`tcpyPI.xarray.open_arco_era5`) and NOAA NCEI IGRA v2 station archives (via
``requests``), reporting empirical status counts, order-of-magnitude frequencies, bimodal
plume prevalence, and top candidate columns for ``tests/data/exotic_soundings.json``.

Usage examples
--------------
Quick smoke survey on a single regional or global ERA5 timestamp::

    python tools/survey_exotic_soundings.py --timestamps 2020-08-15T12:00:00

Full 60-snapshot 5-year x 12-month ARCO-ERA5 + 4-station IGRA v2 (1995-2025) survey::

    python tools/survey_exotic_soundings.py --full-era5 --igra --output survey_results.json
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import math
import zipfile
from pathlib import Path
from typing import Any

import numpy as np

from tcpyPI import (
    EMANUEL_THERMO,
    PotentialIntensityOptions,
    PotentialIntensityStatus,
    potential_intensity,
)
from tcpyPI._numba import njit
from tcpyPI.constants import ThermoConstants
from tcpyPI.parcel import (
    equilibrate_parcel_launch,
    integrate_layer_buoyancy,
    prepare_sounding,
    step_parcel_level,
)
from tcpyPI.thermodynamics import (
    density_temperature,
    mixing_ratio,
    saturation_vapor_pressure,
    total_entropy,
)
from tcpyPI.units import resolve_cf_affine_conversion
from tcpyPI.xarray import ARCO_ERA5_ZARR_URL, open_arco_era5
from tcpyPI.xarray import potential_intensity as xr_potential_intensity

__all__ = [
    "DEFAULT_IGRA_MAX_YEAR",
    "DEFAULT_IGRA_MIN_YEAR",
    "DEFAULT_IGRA_STATIONS",
    "DEFAULT_SURVEY_YEARS",
    "count_ok_bimodal_flat",
    "count_positive_outflow_candidates",
    "default_60_timestamps",
    "dump_corpus_json",
    "survey_arco_era5",
    "survey_igra2",
]

DEFAULT_SURVEY_YEARS: tuple[int, ...] = (1985, 1995, 2005, 2013, 2020)
DEFAULT_IGRA_MIN_YEAR: int = 1995
DEFAULT_IGRA_MAX_YEAR: int = 2025
DEFAULT_IGRA_STATIONS: tuple[tuple[str, str, float], ...] = (
    ("FMM00091334", "Chuuk/Truk", 301.65),
    ("GQM00091212", "Guam", 301.65),
    ("JAM00047678", "Hachijojima", 301.65),
    ("RMM00091376", "Majuro", 301.65),
)
IGRA_BASE_URL = (
    "https://www.ncei.noaa.gov/data/integrated-global-radiosonde-archive/access/data-por"
)


# The two kernels below are compiled with ``cache=False``: this file is imported as
# ``tools.survey_exotic_soundings`` and also executed as a script, and Numba's on-disk cache
# pickles the defining module's import name, which only one of those two contexts can resolve.
@njit(cache=False)
def count_positive_outflow_candidates(
    sst: float,
    p_rmw: float,
    p: np.ndarray,
    t: np.ndarray,
    r: np.ndarray,
    p_top: float = 5000.0,
    pseudo_adiabatic: bool = False,
    thermo: ThermoConstants = EMANUEL_THERMO,
) -> int:
    """Count positive-work candidate LNB outflows of the sea-surface parcel at ``p_rmw``."""
    empty_lp = np.empty(0, dtype=np.float64)
    env, prep_code = prepare_sounding(p, t, r, p_top, False, False, thermo, empty_lp, False)
    if prep_code != 0 or len(env.p) < 2:
        return 0

    p_parcel = p_rmw if p_rmw < env.p[0] else env.p[0]
    es_sst = saturation_vapor_pressure(sst, thermo)
    if not math.isfinite(p_parcel) or p_parcel <= es_sst:
        return 0
    r_parcel = mixing_ratio(es_sst, p_parcel, thermo)

    nlvl = len(env.p)
    jmin = nlvl
    for j in range(nlvl):
        if env.p[j] <= p_parcel:
            jmin = j
            break
    if jmin == nlvl:
        return 0

    log_pp = math.log(p_parcel)
    s_parcel = total_entropy(sst, r_parcel, p_parcel, thermo)
    kappa_dry = thermo.rd / thermo.cpd
    kappa_moist = (thermo.rd + r_parcel * thermo.rv) / (thermo.cpd + r_parcel * thermo.cpv)

    tv_pp = env.Tv[jmin]
    if jmin > 0:
        w = (log_pp - env.log_p[jmin]) / (env.log_p[jmin - 1] - env.log_p[jmin])
        tv_pp += w * (env.Tv[jmin - 1] - env.Tv[jmin])

    t_launch, r_vap_launch, ok_launch = equilibrate_parcel_launch(
        sst, r_parcel, p_parcel, s_parcel, thermo
    )
    if not ok_launch:
        return 0

    r_tot0 = r_vap_launch if pseudo_adiabatic else r_parcel
    b_lower = density_temperature(t_launch, r_tot0, r_vap_launch, thermo) - tv_pp
    log_p_lower = log_pp
    work = 0.0
    t_prev = t_launch
    r_prev = r_vap_launch
    lp_prev = log_pp
    n_candidates = 0

    for j in range(jmin, nlvl):
        pj = env.p[j]
        log_pj = env.log_p[j]
        if pj == p_parcel:
            continue
        tg, rg, ok_step = step_parcel_level(
            pj,
            log_pj,
            sst,
            r_parcel,
            p_parcel,
            log_pp,
            s_parcel,
            kappa_dry,
            kappa_moist,
            t_prev,
            r_prev,
            lp_prev,
            thermo,
        )
        if not ok_step:
            return 0
        t_prev, r_prev, lp_prev = tg, rg, log_pj
        r_tot = rg if pseudo_adiabatic else r_parcel
        b_upper = density_temperature(tg, r_tot, rg, thermo) - env.Tv[j]
        depth = log_p_lower - log_pj
        work_next, peak, frac_lnb = integrate_layer_buoyancy(
            work, b_lower, b_upper, depth, thermo.rd
        )
        if not math.isnan(frac_lnb) and peak > 0.0:
            n_candidates += 1
        work = work_next
        log_p_lower = log_pj
        b_lower = b_upper

    if b_lower > 0.0 and work > 0.0:
        n_candidates += 1
    return n_candidates


@njit(cache=False)
def count_ok_bimodal_flat(
    status_flat: np.ndarray,
    sst_flat: np.ndarray,
    p_rmw_flat: np.ndarray,
    p_pa: np.ndarray,
    t_cols: np.ndarray,
    q_cols: np.ndarray,
    ok_code: int,
    p_top: float = 5000.0,
    thermo: ThermoConstants = EMANUEL_THERMO,
) -> int:
    """Count ``OK`` columns whose sea-surface parcel has ``>= 2`` positive-work LNB candidates."""
    n_col = len(status_flat)
    n_lvl = len(p_pa)
    r_buf = np.empty(n_lvl, dtype=np.float64)
    bimodal = 0
    for i in range(n_col):
        if int(status_flat[i]) != ok_code:
            continue
        for k in range(n_lvl):
            qv = q_cols[i, k]
            r_buf[k] = qv / (1.0 - qv) if (math.isfinite(qv) and 0.0 <= qv < 1.0) else math.nan
        n_cands = count_positive_outflow_candidates(
            sst_flat[i], p_rmw_flat[i], p_pa, t_cols[i], r_buf, p_top, False, thermo
        )
        if n_cands >= 2:
            bimodal += 1
    return bimodal


def dump_corpus_json(corpus: Any) -> str:
    """Serialize the ``tests/data/exotic_soundings.json`` corpus in its canonical layout.

    Nested objects and lists are indented by two spaces as ``json.dumps(corpus, indent=2)``
    would, while every leaf container (an object or list holding only scalars, such as the
    ``p_pa``, ``t_k``, and ``humidity`` arrays) stays on a single line. Floats use
    ``json.dumps`` (``repr``) formatting, so they round-trip bit-identically.
    """
    return _dump_corpus_value(corpus, "") + "\n"


def _dump_corpus_value(value: Any, indent: str) -> str:
    if isinstance(value, dict):
        children = list(value.values())
    elif isinstance(value, list):
        children = value
    else:
        return json.dumps(value)
    if not any(isinstance(child, (dict, list)) for child in children):
        return json.dumps(value)
    inner = indent + "  "
    items = [_dump_corpus_value(child, inner) for child in children]
    if isinstance(value, dict):
        items = [f"{json.dumps(key)}: {item}" for key, item in zip(value, items, strict=True)]
    opening, closing = "{}" if isinstance(value, dict) else "[]"
    body = ",\n".join(inner + item for item in items)
    return f"{opening}\n{body}\n{indent}{closing}"


def default_60_timestamps(years: tuple[int, ...] = DEFAULT_SURVEY_YEARS) -> list[str]:
    """Return the 60 timestamps (15th of each month at 12 UTC across ``years``)."""
    return [f"{yr:04d}-{mo:02d}-15T12:00:00" for yr in years for mo in range(1, 13)]


def _extract_si_snapshot_columns(
    snap: Any, out: Any
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Extract contiguous ``(N_col, N_lvl)`` SI arrays aligned with ``out['status']``."""
    status_da = out["status"]
    horiz_dims = tuple(status_da.dims)
    vdim = next(d for d in snap["temperature"].dims if d not in horiz_dims)

    p_sc, p_off = resolve_cf_affine_conversion(
        str(snap.coords[vdim].attrs.get("units", "hPa")), "pressure", str(vdim)
    )
    sst_sc, sst_off = resolve_cf_affine_conversion(
        str(snap["sea_surface_temperature"].attrs.get("units", "K")), "temperature", "sst"
    )
    t_sc, t_off = resolve_cf_affine_conversion(
        str(snap["temperature"].attrs.get("units", "K")), "temperature", "t"
    )
    q_sc, q_off = resolve_cf_affine_conversion(
        str(snap["specific_humidity"].attrs.get("units", "kg/kg")), "humidity_ratio", "q"
    )

    p_pa = np.ascontiguousarray(
        np.asarray(snap.coords[vdim].values, dtype=np.float64) * p_sc + p_off
    )
    sst_si = (
        np.asarray(
            snap["sea_surface_temperature"].transpose(*horiz_dims).values,
            dtype=np.float64,
        )
        * sst_sc
        + sst_off
    )
    t_si = (
        np.asarray(snap["temperature"].transpose(*horiz_dims, vdim).values, dtype=np.float64) * t_sc
        + t_off
    )
    q_si = (
        np.asarray(snap["specific_humidity"].transpose(*horiz_dims, vdim).values, dtype=np.float64)
        * q_sc
        + q_off
    )
    status_np = np.asarray(status_da.values, dtype=np.uint8)
    p_rmw_np = np.asarray(out["p_rmw"].values, dtype=np.float64)
    n_col = int(status_np.size)
    n_lvl = int(p_pa.size)
    return (
        np.ascontiguousarray(status_np.reshape(n_col)),
        np.ascontiguousarray(sst_si.reshape(n_col)),
        np.ascontiguousarray(p_rmw_np.reshape(n_col)),
        p_pa,
        np.ascontiguousarray(t_si.reshape(n_col, n_lvl)),
        np.ascontiguousarray(q_si.reshape(n_col, n_lvl)),
    )


def survey_arco_era5(
    timestamps: list[str],
    *,
    store: Any = ARCO_ERA5_ZARR_URL,
    lat_slice: slice | None = None,
    lon_slice: slice | None = None,
) -> dict[str, Any]:
    """Scan ``timestamps`` in ARCO-ERA5 and aggregate ``PotentialIntensityStatus`` counts."""
    counts_default: dict[str, int] = {st.name: 0 for st in PotentialIntensityStatus}
    cold_sst_5c_count = 0
    ok_bimodal_count = 0
    total_cols = 0
    snapshots_scanned = 0
    multi_snapshots = 0
    multi_candidates: list[dict[str, Any]] = []

    for ts in timestamps:
        loaded = open_arco_era5(time=ts, lat=lat_slice, lon=lon_slice, store=store).load()
        snaps = (
            [loaded.isel(time=i) for i in range(loaded.sizes["time"])]
            if "time" in loaded.dims
            else [loaded]
        )
        for snap in snaps:
            snapshots_scanned += 1
            if "time" in snap.coords:
                snap_ts = str(
                    np.datetime_as_string(
                        np.asarray(snap.coords["time"].values).astype("datetime64[s]"),
                        unit="s",
                    )
                )
            else:
                snap_ts = str(ts)

            out = xr_potential_intensity(snap, diagnostics=True)
            st_flat, sst_flat, prmw_flat, p_pa, t_cols, q_cols = _extract_si_snapshot_columns(
                snap, out
            )
            status_np = np.asarray(out["status"].values, dtype=np.uint8)

            total_cols += int(st_flat.size)
            cold_sst_5c_count += int(np.sum(np.isfinite(sst_flat) & (sst_flat <= 278.15)))
            ok_bimodal_count += int(
                count_ok_bimodal_flat(
                    st_flat,
                    sst_flat,
                    prmw_flat,
                    p_pa,
                    t_cols,
                    q_cols,
                    int(PotentialIntensityStatus.OK),
                    5000.0,
                    EMANUEL_THERMO,
                )
            )

            for st in PotentialIntensityStatus:
                counts_default[st.name] += int(np.sum(status_np == int(st)))

            multi_mask = status_np == int(PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA)
            if np.any(multi_mask):
                multi_snapshots += 1
                out_lo = xr_potential_intensity(
                    snap, options=PotentialIntensityOptions(equilibrium="lower")
                )
                dv = np.asarray(out_lo["vmax"].values - out["vmax"].values, dtype=np.float64)
                idxs = np.argwhere(multi_mask)
                status_dims = tuple(str(d) for d in out["status"].dims)
                lat_dim = "latitude" if "latitude" in snap.coords else "lat"
                lon_dim = "longitude" if "longitude" in snap.coords else "lon"
                lat_axis = status_dims.index(lat_dim)
                lon_axis = status_dims.index(lon_dim)
                lats = np.asarray(snap.coords[lat_dim].values, dtype=np.float64)
                lons = np.asarray(snap.coords[lon_dim].values, dtype=np.float64)
                for idx_tuple in idxs:
                    iy = int(idx_tuple[lat_axis])
                    ix = int(idx_tuple[lon_axis])
                    multi_candidates.append(
                        {
                            "timestamp_utc": snap_ts,
                            "lat": float(lats[iy]),
                            "lon": float(lons[ix]),
                            "lat_index": iy,
                            "lon_index": ix,
                            "vmax_upper_m_s": float(out["vmax"].values[tuple(idx_tuple)]),
                            "vmax_lower_m_s": float(out_lo["vmax"].values[tuple(idx_tuple)]),
                            "delta_vmax_m_s": float(dv[tuple(idx_tuple)]),
                        }
                    )

    multi_candidates.sort(key=lambda c: c["delta_vmax_m_s"], reverse=True)
    land_cols = counts_default[PotentialIntensityStatus.MISSING_SST.name]
    ocean_cols = total_cols - land_cols
    ok_cols = counts_default[PotentialIntensityStatus.OK.name]
    ocean_rates = {
        k: (v / ocean_cols if ocean_cols > 0 else 0.0)
        for k, v in counts_default.items()
        if k != PotentialIntensityStatus.MISSING_SST.name
    }

    return {
        "store": str(store),
        "snapshots_scanned": snapshots_scanned,
        "total_columns_scanned": total_cols,
        "ocean_columns_scanned": ocean_cols,
        "land_or_sea_ice_columns": land_cols,
        "cold_sst_le_5c_columns": cold_sst_5c_count,
        "ok_columns": ok_cols,
        "ok_bimodal_plume_columns": ok_bimodal_count,
        "ok_bimodal_plume_fraction": (ok_bimodal_count / ok_cols if ok_cols > 0 else 0.0),
        "snapshots_with_multiple_equilibria": multi_snapshots,
        "status_counts": counts_default,
        "ocean_frequencies": ocean_rates,
        "top_multiple_equilibria_candidates": multi_candidates[:25],
    }


def _iter_igra2_profiles(
    text: str,
    min_year: int = DEFAULT_IGRA_MIN_YEAR,
    max_year: int = DEFAULT_IGRA_MAX_YEAR,
) -> list[tuple[str, np.ndarray, np.ndarray, np.ndarray]]:
    """Parse 00Z/12Z thermodynamic profiles from an IGRA v2 file in ``[min_year, max_year]``."""
    lines = text.splitlines()
    out: list[tuple[str, np.ndarray, np.ndarray, np.ndarray]] = []
    idx = 0
    n = len(lines)
    while idx < n:
        hdr = lines[idx]
        if not hdr.startswith("#"):
            idx += 1
            continue
        numlev = int(hdr[32:36])
        year = int(hdr[13:17])
        hour = int(hdr[24:26])
        body = lines[idx + 1 : idx + 1 + numlev]
        idx += 1 + numlev
        if year < min_year or year > max_year or hour not in (0, 12):
            continue

        p_list: list[float] = []
        t_list: list[float] = []
        r_list: list[float] = []
        last_fin_p = math.inf
        for row in body:
            if int(row[0:1]) == 3:
                continue
            pres = int(row[9:15])
            temp = int(row[22:27])
            rh = int(row[28:33])
            dpdp = int(row[34:39])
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
            p_list.append(pv)
            t_list.append(tv)
            r_list.append(rv)
        if len(p_list) >= 2:
            out.append(
                (
                    hdr.strip(),
                    np.asarray(p_list, dtype=np.float64),
                    np.asarray(t_list, dtype=np.float64),
                    np.asarray(r_list, dtype=np.float64),
                )
            )
    return out


def survey_igra2(
    stations: tuple[tuple[str, str, float], ...] = DEFAULT_IGRA_STATIONS,
    *,
    min_year: int = DEFAULT_IGRA_MIN_YEAR,
    max_year: int = DEFAULT_IGRA_MAX_YEAR,
) -> dict[str, Any]:
    """Download and scan NOAA IGRA v2 station archives in ``[min_year, max_year]``."""
    import requests

    counts_strict: dict[str, int] = {st.name: 0 for st in PotentialIntensityStatus}
    counts_zero_hum: dict[str, int] = {st.name: 0 for st in PotentialIntensityStatus}
    concurrent_miss_hum_to_top_trunc = 0
    total_soundings = 0
    per_station: dict[str, int] = {}
    station_archives: dict[str, dict[str, Any]] = {}
    opts_zero_hum = PotentialIntensityOptions(missing_upper_humidity="zero")

    for code, label, sst_assumed in stations:
        url = f"{IGRA_BASE_URL}/{code}-data.txt.zip"
        resp = requests.get(url, timeout=120)
        resp.raise_for_status()
        raw_bytes = resp.content
        sha256_hex = hashlib.sha256(raw_bytes).hexdigest()
        with zipfile.ZipFile(io.BytesIO(raw_bytes)) as zf:
            names = zf.namelist()
            raw_text = zf.read(names[0]).decode("ascii", errors="replace")

        profiles = _iter_igra2_profiles(raw_text, min_year=min_year, max_year=max_year)
        station_key = f"{code} ({label})"
        per_station[station_key] = len(profiles)
        station_archives[station_key] = {
            "url": url,
            "last_modified": resp.headers.get("Last-Modified"),
            "content_length": int(resp.headers.get("Content-Length", len(raw_bytes))),
            "sha256": sha256_hex,
            "profiles_scanned": len(profiles),
        }
        total_soundings += len(profiles)

        for _hdr, p_arr, t_arr, r_arr in profiles:
            msl = float(p_arr[0]) if math.isfinite(p_arr[0]) else 101_000.0
            res_s = potential_intensity(
                sst=sst_assumed,
                msl=msl,
                p=p_arr,
                t=t_arr,
                mixing_ratio=r_arr,
            )
            res_z = potential_intensity(
                sst=sst_assumed,
                msl=msl,
                p=p_arr,
                t=t_arr,
                mixing_ratio=r_arr,
                options=opts_zero_hum,
            )
            st_s = PotentialIntensityStatus(int(res_s.status))
            st_z = PotentialIntensityStatus(int(res_z.status))
            counts_strict[st_s.name] += 1
            counts_zero_hum[st_z.name] += 1
            if (
                st_s == PotentialIntensityStatus.MISSING_HUMIDITY
                and st_z == PotentialIntensityStatus.OK_TOP_TRUNCATED
            ):
                concurrent_miss_hum_to_top_trunc += 1

    return {
        "stations_scanned": per_station,
        "station_archives": station_archives,
        "min_year": min_year,
        "max_year": max_year,
        "total_soundings_scanned": total_soundings,
        "status_counts_strict_default": counts_strict,
        "status_counts_zero_upper_humidity": counts_zero_hum,
        "concurrent_missing_humidity_to_top_truncated": concurrent_miss_hum_to_top_trunc,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--timestamps",
        nargs="+",
        default=None,
        help="Explicit ISO timestamps to scan in ARCO-ERA5 (e.g. 2020-08-15T12:00:00).",
    )
    parser.add_argument(
        "--full-era5",
        action="store_true",
        help="Scan all 60 timestamps (15th of each month x 1985, 1995, 2005, 2013, 2020).",
    )
    parser.add_argument(
        "--igra",
        action="store_true",
        help="Download and scan the 4 reference NOAA IGRA v2 stations.",
    )
    parser.add_argument(
        "--min-year",
        type=int,
        default=DEFAULT_IGRA_MIN_YEAR,
        help=f"Inclusive start year for IGRA v2 filtering (default: {DEFAULT_IGRA_MIN_YEAR}).",
    )
    parser.add_argument(
        "--max-year",
        type=int,
        default=DEFAULT_IGRA_MAX_YEAR,
        help=f"Inclusive end year for IGRA v2 filtering (default: {DEFAULT_IGRA_MAX_YEAR}).",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=None,
        help="Optional JSON path to write aggregated survey summary.",
    )
    args = parser.parse_args()

    report: dict[str, Any] = {}
    ts_list = default_60_timestamps() if args.full_era5 else (args.timestamps or [])
    if ts_list:
        report["arco_era5"] = survey_arco_era5(ts_list)
    if args.igra:
        report["noaa_igra2"] = survey_igra2(min_year=args.min_year, max_year=args.max_year)
    if not report:
        parser.error("Specify --timestamps ..., --full-era5, and/or --igra.")

    encoded = json.dumps(report, indent=2)
    if args.output is not None:
        args.output.write_text(encoded + "\n", encoding="utf-8")
    print(encoded)


if __name__ == "__main__":
    main()
