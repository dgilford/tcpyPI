# tcpyPI: Potential Intensity Calculations in Python

<p align="center">
<img src="./figures/readme_image.png" alt="" width="720" height="480">
</p>

`tcpyPI` ("pyPI") computes tropical cyclone potential intensity (PI) following [Bister & Emanuel (2002)](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2001JD000776) (BE02), originally implemented in FORTRAN and MATLAB (`pcmin.m`) by Prof. Kerry Emanuel (MIT).

Version 2 is a ground-up modernization built around:
- **Canonical SI units** (`K`, `Pa`, `kg/kg` $\to$ `m/s`, `Pa`, `K`, `Pa`) with explicit `mixing_ratio` vs `specific_humidity` handling.
- **Full `float64` root-finding** (safeguarded analytical-derivative Newton parcel entropy inversion + Chandrupatla's inverse-quadratic eyewall pressure solver to `1e-8 Pa`).
- **Multi-core Numba batch execution** (~`0.12 s` for 126,144 MERRA-2 columns on 24 threads) with automatic GIL-released serial execution inside Dask worker threads.
- **Mutually exclusive `PIStatus` codes** (`uint8` enum + CF-1.8 `flag_values` / `flag_meanings`).
- **Lazy, independent `pint`, `xarray`, and `pint-xarray` support** with zero extra hard dependencies beyond `numpy>=2.0` and `numba>=0.60`.

If you have questions or feedback, please [contact Daniel Gilford](mailto:dgilford@climatecentral.org) or open an [Issue](https://github.com/dgilford/tcpyPI/issues).

## Citation

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.3756005-1682D4.svg)](https://doi.org/10.5281/zenodo.3756005)

If you use `tcpyPI` in scientific work, please cite **both** the GMD paper and the software archive:

> Gilford, D. M.: pyPI (v1.3): Tropical Cyclone Potential Intensity Calculations in Python, Geosci. Model Dev., 14, 2351–2369, https://doi.org/10.5194/gmd-14-2351-2021, 2021.

> Gilford, D. M.: tcpyPI (pyPI): Tropical Cyclone Potential Intensity Calculations in Python. Zenodo. https://doi.org/10.5281/zenodo.3756005

## Installation

Requires **Python 3.12+**, `numpy >= 2.0`, and `numba >= 0.60`:

```bash
pip install tcpypi
```

`xarray`, `dask`, `pint`, and `pint-xarray` are detected lazily when installed—no extras flags are required.

## Quick Start

### 1. NumPy / SI Arrays (or `pint.Quantity`)

```python
import numpy as np
import tcpyPI

# Single sounding or N-D batch (..., nlev) in canonical SI units (K, Pa, kg/kg).
# Both surface-first (decreasing p) and top-first (increasing p) profiles are accepted.
res = tcpyPI.potential_intensity(
    sst=302.15,
    msl=101000.0,
    p=p_pa,                   # (nlev,) or (..., nlev) in Pa
    t=t_kelvin,               # (..., nlev) in K
    specific_humidity=q_kgkg, # OR mixing_ratio=r_kgkg (provide exactly one)
    diagnostics=True,
)

print(res.vmax, res.pmin, res.t_outflow, res.p_outflow, res.status)
print(res.status_counts())
```

When `pint.Quantity` inputs are passed, outputs are converted from arbitrary compatible units (e.g. `degC`, `hPa`, `g/kg`) and returned wrapped in the caller's own `pint.UnitRegistry`.

### 2. `xarray` Datasets & Dask (`tcpyPI.xarray`)

```python
import xarray as xr
import tcpyPI.xarray as xr_pi

ds = xr.open_dataset("era5_monthly.nc", chunks={"time": 4})

# Auto-detects ERA5 / MERRA-2 / CMIP6 / GFS / JRA / WRF variable names and normalizes units lazily:
pi_ds = xr_pi.potential_intensity(ds, diagnostics=True)

# Stream a day/region directly from Google Cloud's public ARCO-ERA5 Zarr (no API key needed):
era5_day = xr_pi.open_arco_era5(time="2024-09-10", lat=slice(15, 35), lon=slice(260, 285))
era5_pi = xr_pi.potential_intensity(era5_day)

# Or map variable names explicitly (e.g. legacy sample_data.nc where 'q' is mixing ratio):
sample = xr.open_dataset("data/sample_data.nc")
sample_pi = xr_pi.potential_intensity(
    sample, sst="sst", msl="msl", p="p", t="t", mixing_ratio="q"
)
```

## Status Codes (`PIStatus`)

`res.status` (and `pi_ds["status"]`) is a mutually exclusive `uint8` code grouped by decade:

| Code | `PIStatus` | Meaning & Postconditions |
| ---: | :--- | :--- |
| `0` | `OK` | Positive equilibrium PI (`vmax > 0`; all float outputs finite) |
| `1` | `ZERO_PI_NO_BUOYANCY` | Valid zero PI with `CAPE* == 0` (`vmax == 0`, `pmin` finite, `t_outflow = p_outflow = NaN`) |
| `2` | `ZERO_PI_SUBCRITICAL` | Valid zero PI with `0 < CAPE* <= CAPE_m` (`vmax == 0`, `pmin`, `t_outflow`, `p_outflow` finite) |
| `3` | `OK_TOP_TRUNCATED` | Positive PI (`vmax > 0`), but saturated parcel remained buoyant at highest level `>= ptop` |
| `4` | `OK_OUTFLOW_AMBIGUOUS` | Positive PI (`vmax > 0`) at a collapsed bracket where `t_outflow` switches across tied outflow layers (`residual` stored in diagnostics) |
| `5` | `OK_MULTIPLE_EQUILIBRIA` | Multiple locally stable eyewall equilibria exist across a mid-level CIN barrier (`equilibrium="upper"` or `"lower"` selects which is reported) |
| `10` | `MISSING_SST` | `sst` is `NaN` (e.g. land mask; all float outputs `NaN`) |
| `11` | `COLD_SST` | `sst <= options.sst_min` when `sst_min` is configured |
| `20` | `MISSING_PRESSURE` | `NaN` in `msl` or column `p` |
| `21` | `MISSING_TEMPERATURE` | `NaN` in retained `t` (`p >= ptop`) |
| `22` | `MISSING_SURFACE_HUMIDITY` | `NaN` humidity at lowest valid launch level |
| `23` | `MISSING_HUMIDITY` | `NaN` humidity aloft when `missing_upper_humidity="reject"` |
| `24` | `UNPHYSICAL_INPUT` | Out-of-range temperature/pressure/humidity or boiling surface state |
| `30` | `HYPERCANE_NO_EQUILIBRIUM` | Supercritical state where `G(p_rmw) < p_rmw` everywhere down to the vapor/sounding floor |
| `32` | `SOLVER_NONCONVERGENCE` | Parcel or eyewall iteration failed to converge |

Use `res.ok` (`status < 10`) to mask valid physical equilibria.

## Configuration (`PIOptions` & `ThermoConstants`)

```python
from tcpyPI import EMANUEL_THERMO, PHYSICAL_THERMO, PIOptions, potential_intensity

opts = PIOptions(
    ck_cd=0.9,                        # Enthalpy / momentum exchange ratio Ck/Cd
    pseudo_adiabatic=False,           # False = reversible ascent; True = pseudo-adiabatic
    dissipative_heating=True,         # True = include SST / T_outflow dissipative heating
    v_reduc=0.8,                      # Gradient-to-10 m wind reduction factor
    eye_exponent=2.0,                 # Eye pressure profile exponent b
    ptop=5000.0,                      # Inclusive upper-level cutoff in Pa (50 hPa)
    sst_min=None,                     # Optional cold-SST mask threshold in K (e.g. 278.15)
    p_rmw_min=None,                   # Optional RMW pressure floor in Pa (None = turnover check)
    subsurface_nans="reject",         # "reject" or "skip" terrain-masked bottom NaNs
    missing_upper_humidity="reject",  # "reject" or "zero" missing upper-level humidity
    equilibrium="upper",              # "upper" (ambient spin-up) or "lower" (deep finite-amplitude)
)

# Compare Emanuel's tuned liquid heat capacity (cl = 2500 J/(kg K)) vs physical (4190 J/(kg K)):
res_phys = potential_intensity(..., options=opts, thermo=PHYSICAL_THERMO)
```

## Migrating from v1 (`tcpyPI.legacy`)

To keep the root `tcpyPI` namespace clean in v2, the v1 mixed-unit entrypoints now live in **`tcpyPI.legacy`** (`from tcpyPI.legacy import pi, cape, log_decompose_pi, pi_log_decomposition, solve_temperature_from_entropy`, emitting `DeprecationWarning`; calling `tcpyPI.pi(...)` directly on the root package raises a `TypeError` pointing to `tcpyPI.potential_intensity` and `tcpyPI.legacy`):

1. **Units**: `potential_intensity()` and `lift_parcel()` take canonical **SI** (`K`, `Pa`, `kg/kg`) and return `pmin` and `p_outflow` in **`Pa`**. Bare NumPy inputs run a best-effort full-array plausibility guard against obvious `degC`, `hPa`, or `> 1` humidity arrays, though very dry `g/kg` profiles (`<= 1`) overlap valid `kg/kg` magnitudes—use `tcpyPI.xarray.potential_intensity()` (with CF `units`) or `pint.Quantity` inputs for explicit unit conversion.
2. **Humidity**: Specify **either** `mixing_ratio=` ($r = m_v / m_d$) **or** `specific_humidity=` ($q = m_v / (m_d + m_v)$) explicitly—ERA5's `"q"` is specific humidity and is converted internally via $r = q / (1 - q)$.
3. **Updated physical defaults & shim safety**:
   - No hardcoded `SST <= 5 °C` `NaN` cliff by default (`PIOptions(sst_min=278.15)` restores it).
   - Eyewall launch pressure clamps to the lowest valid sounding pressure `min(p_rmw, p_lowest)` rather than literal `1000 hPa`.
   - Hypercane non-equilibrium (`PIStatus.HYPERCANE_NO_EQUILIBRIUM`) is detected mathematically after searching down to the vapor/sounding floor rather than bailing out at a hardcoded `400 hPa` floor (`PIOptions(p_rmw_min=40_000.0)` restores the `400 hPa` floor). When multiple locally stable equilibria exist across a CIN cap (`PIStatus.OK_MULTIPLE_EQUILIBRIA`), `equilibrium="upper"` (default) reports the highest-pressure equilibrium and `equilibrium="lower"` reports the deepest stable equilibrium.
   - Upper-level `NaN` humidity is rejected by default (`PIStatus.MISSING_HUMIDITY`); pass `PIOptions(missing_upper_humidity="zero")` for radiosondes whose hygrometers cut out aloft. Both v2 and `tcpyPI.legacy.pi()` require finite launch-level humidity (`R[first_valid]`): a missing surface humidity now returns `IFL = 3` (`NaN`) rather than v1's silent surface zero-fill.

## Authors & License

* **Daniel M. Gilford, PhD** — *Creation, Development, & Maintenance* ([GitHub](https://github.com/dgilford))
* **Ben Mares** — *Modernization & v2 Architecture* ([GitHub](https://github.com/maresb))
* **Daniel Rothenberg, PhD** — *Original Numba Optimization & Sample Code* ([GitHub](https://github.com/darothen))

Licensed under the MIT License — see [LICENSE](LICENSE).
