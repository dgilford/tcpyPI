# tcpyPI: Potential Intensity Calculations in Python

<p align="center">
<img src="./figures/readme_image.png" alt="" width="720" height="480">
</p>

`tcpyPI` ("pyPI") computes tropical cyclone potential intensity (PI) following [Bister & Emanuel (2002)](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2001JD000776) (BE02), originally implemented in FORTRAN and MATLAB (`pcmin.m`) by Prof. Kerry Emanuel (MIT).

Version 2 is a ground-up modernization built around:
- **Canonical SI units** (`K`, `Pa`, `kg/kg` $\to$ `m/s`, `Pa`, `K`, `Pa`) with explicit `mixing_ratio` vs `specific_humidity` handling.
- **Full `float64` root-finding** (safeguarded analytical-derivative Newton parcel entropy inversion + Chandrupatla's inverse-quadratic eyewall pressure solver to `1e-8 Pa`, with a fast proof that the root found is the only equilibrium and exhaustive sweeps for the rare column where it is not — see [`docs/solver_mathematics.md`](docs/solver_mathematics.md)).
- **Multi-core Numba batch execution** (about `200,000` columns/s on 24 threads for the bundled sample grid) with automatic GIL-released serial execution inside Dask worker threads.
- **Mutually exclusive `PotentialIntensityStatus` codes** (`uint8` enum + CF-1.8 `flag_values` / `flag_meanings`).
- **Lazy, independent `pint`, `xarray`, and `pint-xarray` support** with zero extra hard dependencies beyond `numpy>=2.0` and `numba>=0.60`.

If you have questions or feedback, please [contact Daniel Gilford](mailto:dgilford@climatecentral.org) or open an [Issue](https://github.com/dgilford/tcpyPI/issues).

## Citation

`tcpyPI` (pyPI) was developed by [Daniel Gilford](https://github.com/dgilford) and is archived on Zenodo. A machine-readable [`CITATION.cff`](CITATION.cff) is included.

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.3756005-1682D4.svg)](https://doi.org/10.5281/zenodo.3756005)

If you use pyPI in your work, please cite **both** the paper and the software. The Zenodo **concept DOI** below always resolves to the latest version (cite a specific version DOI if you need it, e.g. `10.5281/zenodo.24980122` for v1.6.0):

> Gilford, D. M.: pyPI (v1.3): Tropical Cyclone Potential Intensity Calculations in Python, Geosci. Model Dev., 14, 2351–2369, https://doi.org/10.5194/gmd-14-2351-2021, 2021.

and

> Gilford, D. M. and Mares, B.: tcpyPI (pyPI): Tropical Cyclone Potential Intensity Calculations in Python. Zenodo. https://doi.org/10.5281/zenodo.3756005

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

# Stream one hourly snapshot/region directly from Google Cloud's public ARCO-ERA5 Zarr
# (each hourly variable is stored as a single global Zarr chunk; no API key needed):
era5_snap = xr_pi.open_arco_era5(
    time="2020-09-10T12:00:00", lat=slice(15, 35), lon=slice(260, 285)
)
# Optional: spectral ERA5 fields occasionally contain tiny negative specific humidities
# (~-1e-7 to -5e-6 kg/kg); v2 flags r < 0 as UNPHYSICAL_INPUT unless clipped to zero:
era5_snap["specific_humidity"] = era5_snap["specific_humidity"].clip(min=0.0)
era5_pi = xr_pi.potential_intensity(era5_snap)

# Or map variable names explicitly (e.g. legacy sample_data.nc where 'q' is mixing ratio):
sample = xr.open_dataset("data/sample_data.nc")
sample_pi = xr_pi.potential_intensity(
    sample, sst="sst", msl="msl", p="p", t="t", mixing_ratio="q"
)
```

When using Dask with `pint-xarray`, chunk the input before quantifying it, or use
`ds.pint.chunk(...)` on a quantified dataset. The result combines Pint quantities
with plain arrays such as `status`. For this combination, xarray's `Dataset.compute()`
can raise `Mixing chunked array types is not supported`. Use Dask to compute the
whole dataset while keeping the units and integer flags.

```python
import dask

(result,) = dask.compute(pi_ds)
```

### 3. Standardized Sounding & Fixed-Point Diagnostics (`tcpyPI.plotting`)

When `matplotlib` is installed, `tcpyPI.plotting.plot_sounding` renders a 4-panel diagnostic figure (environmental $T$/$T_d$/$T_v$ & sea-surface parcel path, parcel buoyancy $\Delta T_\rho$, cumulative work $W^*(p)$ vs $W_b(p)$, and the eyewall fixed-point residual $F(p_{\text{rmw}}) = G(p_{\text{rmw}}) - p_{\text{rmw}}$ with equilibrium and outflow-jump markers):

```python
from tcpyPI.plotting import plot_sounding

fig = plot_sounding(
    sst=302.15, msl=101000.0, p=p_pa, t=t_kelvin, specific_humidity=q_kgkg,
    title="Deep-Tropical Sounding Diagnostics",
)
fig.savefig("sounding_diagnostics.png", dpi=150)
```

## Equilibrium search diagnostics

With `diagnostics=True`, inspect `res.diagnostics.solver_tier` or the xarray variable
`solver_tier`. Scalars use `tcpyPI.SolverTier` and arrays store the same codes as `int8`.
The highest stage reached is recorded even if the search fails.

| Code | Stage | Work required |
| ---: | :--- | :--- |
| −1 | `NOT_RUN` | Input screening stopped the calculation before the pressure solve. |
| 0 | `ORDINARY` | Predict an equilibrium and check uniqueness over the pressure domain. |
| 1 | `REFINED` | Tighten the pressure bounds or retry the uniqueness check. |
| 2 | `GLOBAL` | Search the remaining interval for the highest and lowest roots. |
| 3 | `EXCEPTIONAL` | Use separate bounds across an outflow switch or decide a cell at the pressure resolution limit. |

`res.diagnostics.adversarial` and the xarray variable `adversarial` are true at tier 2
or higher. A single valid root can require a global search. Use `status` for the physical
outcome and `multiple_equilibria` for the presence of distinct roots. The tier describes
the algorithm's work and can change as the solver improves.

## Status Codes (`PotentialIntensityStatus`)

`res.status` (and `pi_ds["status"]`) is a mutually exclusive `uint8` code grouped by decade:

| Code | `PotentialIntensityStatus` | Meaning & Postconditions |
| ---: | :--- | :--- |
| `0` | `OK` | Positive equilibrium PI (`vmax > 0`; all float outputs finite) |
| `1` | `ZERO_NO_BUOYANCY` | Valid zero PI with `CAPE* == 0` (`vmax == 0`, `pmin` finite, `t_outflow = p_outflow = NaN`) |
| `2` | `ZERO_SUBCRITICAL` | Valid zero PI with `0 < CAPE* <= CAPE_m` (`vmax == 0`, `pmin`, `t_outflow`, `p_outflow` finite) |
| `3` | `OK_TOP_TRUNCATED` | Positive PI (`vmax > 0`), but saturated parcel remained buoyant at highest level `>= p_top` |
| `4` | `OK_OUTFLOW_AMBIGUOUS` | Positive PI (`vmax > 0`) at a collapsed bracket where `t_outflow` switches across tied outflow layers (`residual` stored in diagnostics) |
| `5` | `OK_MULTIPLE_EQUILIBRIA` | Clean positive equilibrium (`vmax > 0`, outflow `< p_top`) where deeper-regime probing detects multiple stable eyewall equilibria (`equilibrium="upper"` or `"lower"` selects which is reported; pass `diagnostics=True` to inspect `diagnostics.multiple_equilibria` when primary status is `1..4`) |
| `10` | `MISSING_SST` | `sst` is `NaN` (e.g. land mask; all float outputs `NaN`) |
| `11` | `COLD_SST` | `sst <= options.sst_min` when `sst_min` is configured |
| `20` | `MISSING_PRESSURE` | `NaN` in `msl` or column `p` |
| `21` | `MISSING_TEMPERATURE` | `NaN` in retained `t` (`p >= p_top`) |
| `22` | `MISSING_SURFACE_HUMIDITY` | `NaN` humidity at lowest valid launch level |
| `23` | `MISSING_HUMIDITY` | `NaN` humidity aloft when `missing_upper_humidity="reject"` |
| `24` | `UNPHYSICAL_INPUT` | Out-of-range temperature/pressure/humidity or boiling surface state |
| `30` | `HYPERCANE_NO_EQUILIBRIUM` | Supercritical state where `G(p_rmw) < p_rmw` everywhere down to the vapor/sounding floor |
| `32` | `SOLVER_NONCONVERGENCE` | Parcel or eyewall iteration failed to converge |

Use `res.ok` (`status < 10`) to mask valid physical equilibria.

Two inherited BE02 conventions to keep in mind when interpreting outputs:
- `OK` (`vmax > 0`) does not guarantee `sst > t_outflow`: shallow near-surface plumes (`955–1000 hPa`) driven by moisture virtual buoyancy can have `CAPE* > CAPE_m` with `t_outflow >= sst`, yielding negative Carnot `efficiency` and `NaN` for `ln_vmax2`, `ln_eff`, and `ln_diseq`.
- On zero-PI columns (`1` and `2`), `pmin` can exceed `diagnostics.p_rmw` when `CAPE* < CAPE_m` while `CAPE_m > CAPE_ambient`, because BE02 weights `CAPE* - CAPE_m` by `0.5 * (1 + 1/b)` (`0.75` for `b = 2`) at the storm center versus `0.5` at the eyewall.

## Configuration (`PotentialIntensityOptions` & `ThermoConstants`)

```python
from tcpyPI import (
    EMANUEL_THERMO,
    PHYSICAL_THERMO,
    PotentialIntensityOptions,
    potential_intensity,
)

opts = PotentialIntensityOptions(
    ck_cd=0.9,                        # Enthalpy / momentum exchange ratio Ck/Cd
    pseudo_adiabatic=False,           # False = reversible ascent; True = pseudo-adiabatic
    dissipative_heating=True,         # True = include SST / T_outflow dissipative heating
    wind_reduction=0.8,               # Gradient-to-10 m wind reduction factor
    eye_exponent=2.0,                 # Eye pressure profile exponent b
    p_top=5000.0,                     # Inclusive upper-level cutoff in Pa (50 hPa)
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

To keep the root `tcpyPI` and `tcpyPI.constants` namespaces clean and strictly SI in v2, the v1 mixed-unit entrypoints and constants now live in **`tcpyPI.legacy`**:

```python
from tcpyPI.legacy import (
    cape,
    constants,
    log_decompose_pi,
    pi,
    pi_log_decomposition,
    solve_temperature_from_entropy,
)
```

- **Removed root & module paths**: `from tcpyPI import pi, cape` (and importing the 27 v1 star-imported constants/utilities from root `tcpyPI` or mixed-unit constants from `tcpyPI.constants`) fails immediately at import time with `ImportError`, while attribute access (`tcpyPI.pi`, `tcpyPI.CPD`, `tcpyPI.constants.ptop`) raises `AttributeError` with explicit migration hints (`from tcpyPI.legacy import ...`, `from tcpyPI.legacy.constants import ...`, or `from tcpyPI.utilities import ...`). The legacy `tcpyPI.pi` and `tcpyPI.cape` submodule paths are also removed (`ModuleNotFoundError`); replace `from tcpyPI.pi import pi, cape` with `from tcpyPI.legacy import pi, cape` (or `from tcpyPI import potential_intensity, lift_parcel`).
- **Units**: `potential_intensity()` and `lift_parcel()` take canonical **SI** (`K`, `Pa`, `kg/kg`) and return `pmin` and `p_outflow` in **`Pa`**. Bare NumPy inputs run a best-effort full-array plausibility guard against obvious `degC`, `hPa`, or `> 1` humidity arrays, though very dry `g/kg` profiles (`<= 1`) overlap valid `kg/kg` magnitudes. `tcpyPI.xarray.potential_intensity()` requires explicit CF `attrs["units"]` (or `pint-xarray` quantification) by default; pass `assume_si_units=True` only when `xarray` operations have stripped `units` from arrays already in canonical SI.
- **Humidity**: Specify **either** `mixing_ratio=` ($r = m_v / m_d$) **or** `specific_humidity=` ($q = m_v / (m_d + m_v)$) explicitly—ERA5's `"q"` is specific humidity and is converted internally via $r = q / (1 - q)$.
- **Updated physical defaults & shim safety**:
  - No hardcoded `SST <= 5 °C` `NaN` cliff by default (`PotentialIntensityOptions(sst_min=278.15)` restores it).
  - Eyewall launch pressure clamps to the lowest valid sounding pressure `min(p_rmw, p_lowest)` rather than literal `1000 hPa`.
  - Hypercane non-equilibrium (`PotentialIntensityStatus.HYPERCANE_NO_EQUILIBRIUM`) is detected mathematically after searching down to the vapor/sounding floor rather than bailing out at a hardcoded `400 hPa` floor (`PotentialIntensityOptions(p_rmw_min=40_000.0)` restores the `400 hPa` floor). When deeper-regime probing detects multiple locally stable equilibria (`PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA`, or `diagnostics.multiple_equilibria` when `diagnostics=True`), `equilibrium="upper"` (default) reports the highest-pressure equilibrium and `equilibrium="lower"` reports the deepest stable equilibrium found.
  - Upper-level `NaN` humidity is rejected by default (`PotentialIntensityStatus.MISSING_HUMIDITY`); pass `PotentialIntensityOptions(missing_upper_humidity="zero")` for radiosondes whose hygrometers cut out aloft. Negative humidity (`r < 0` or `q < 0`, such as spectral-ringing ERA5 cells) returns `PotentialIntensityStatus.UNPHYSICAL_INPUT` (`24`); clip spectral fields with `q.clip(min=0.0)` when zeroing trace negative artefacts is desired. In `tcpyPI.legacy.pi()`, missing launch-level humidity (`R[first_valid]` is `NaN`) returns `IFL = 3` (`NaN`); `NaN` temperatures strictly above `ptop` (`P < ptop`) are discarded before missing checks; `miss_handle=0` with leading subsurface `NaN`s launches the ambient parcel from `first_valid` (`IFL = 1`, finite `PMIN`); negative `R < 0` returns `IFL = 0` (`NaN`); and near-saturated boundary parcels (`e_v > e_s(T)`) equilibrate isentropically at launch (`<= 0.004 m/s` difference on 4 sample columns).

## Following one calculation

Start with `potential_intensity` in [the NumPy driver](src/tcpyPI/_potential_intensity.py).
It takes two surface fields (SST and mean sea-level pressure) and three profiles
(pressure, temperature and humidity). [The input helpers](src/tcpyPI/_inputs.py)
preserve the distinction between specific humidity and mixing ratio through validation.
The batch driver, `_solve_pi`, converts specific humidity to mixing ratio, broadcasts
the horizontal dimensions and sends each column to [`solve_pi_column`](src/tcpyPI/_batch.py).

For one column, follow [`prepare_sounding`](src/tcpyPI/parcel.py) and then
[`predict_root`](src/tcpyPI/_column.py). If the solver can prove the candidate is unique,
it returns that equilibrium. Otherwise [the equilibrium search](src/tcpyPI/_equilibria.py)
checks for additional solutions. The [mathematical notes](docs/solver_mathematics.md)
explain the bounds used in both paths.

The [xarray entry point](src/tcpyPI/xarray.py) calls `_solve_pi` once per block.
To check which data enter the calculation, use `tcpyPI.xarray.identify_dataset_variables(ds)`.
[Field discovery](src/tcpyPI/_xarray_fields.py) selects the variables,
[grid interpretation](src/tcpyPI/_xarray_grid.py) distinguishes levels from columns,
and [unit conversion](src/tcpyPI/_xarray_units.py) puts the fields in SI.

## Sample Data, Outputs, and Notebooks

* **[sample_data.nc](./data/sample_data.nc)** - Monthly mean MERRA-2 fields for 2004 with the BE02 MATLAB outputs, in the v1 mixed units (`degC`, `hPa`, `g/kg`).
* **[run_sample.py](run_sample.py)** - Computes PI over the sample data with the v2 API. `python run_sample.py` writes **[raw_sample_output.nc](./data/raw_sample_output.nc)** (`vmax`, `pmin`, `t_outflow`, `p_outflow`, `status`) and **[full_sample_output.nc](./data/full_sample_output.nc)** (the same plus the diagnostics). Both are in SI units, with `pmin` and `p_outflow` in `Pa`, and the checked-in copies are what the script writes.
* **[notebooks/](./notebooks)** - The validation and analysis notebooks of Gilford (2021). They call the v1 mixed-unit functions through `tcpyPI.legacy`; their stored cell outputs date from v1.

## MATLAB References (`matlab_scripts/`)

* **[reference_calculations.m](./matlab_scripts/reference_calculations.m)** - Script used to generate sample BE02 MATLAB output data from original MERRA2 files monthly mean; included for posterity and transparency
* **[pcmin_2016.m](./matlab_scripts/pcmin_2016.m)** - Kerry Emanuel’s MATLAB routine with Daniel Gilford’s documented 2015–16 modifications, used in the analyses of Gilford et al. ([2017](https://journals.ametsoc.org/doi/abs/10.1175/JCLI-D-16-0827.1), [2019](https://journals.ametsoc.org/doi/10.1175/MWR-D-19-0021.1)).
* **[MATLAB patch series](./matlab_scripts/README.md#replay-the-pi-method-changes)** - Replay the PI and CAPE changes from Emanuel’s 2017 routine through tcpyPI v1.6 in Octave.

## Authors & License

* **Daniel M. Gilford, PhD** — *Creation, Development, & Maintenance* ([GitHub](https://github.com/dgilford))
* **Ben Mares** — *Modernization & v2 Architecture* ([GitHub](https://github.com/maresb))
* **Daniel Rothenberg, PhD** — *Original Numba Optimization & Sample Code* ([GitHub](https://github.com/darothen))

Licensed under the MIT License — see [LICENSE](LICENSE).
