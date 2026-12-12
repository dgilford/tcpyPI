"""Compute potential intensity and diagnostics over the MERRA-2 2004 sample dataset."""

from __future__ import annotations

import importlib.util
from pathlib import Path
from typing import Any

import xarray as xr

import tcpyPI.xarray as xr_pi
from tcpyPI import PotentialIntensityOptions

DATA_DIR = Path("data")
SAMPLE_DATA_PATH = DATA_DIR / "sample_data.nc"


def save_dataset(ds: xr.Dataset, fn: str | Path) -> None:
    """Save ``ds`` to a NetCDF file using whichever NetCDF backend is installed."""
    engine: str | None = None
    if (
        importlib.util.find_spec("netCDF4") is None
        and importlib.util.find_spec("h5netcdf") is not None
    ):
        engine = "h5netcdf"
    ds.to_netcdf(fn, engine=engine)


def run_sample_dataset(
    fn: str | Path = SAMPLE_DATA_PATH,
    *,
    dim: str = "p",
    ck_cd: float = 0.9,
    diagnostics: bool = False,
    **kwargs: Any,
) -> xr.Dataset:
    """Calculate potential intensity over ``sample_data.nc`` via ``tcpyPI.xarray``.

    Note that in the historical MERRA-2 ``sample_data.nc`` file, variable ``"q"`` stores
    water-vapor mixing ratio in ``g/kg``, so ``mixing_ratio="q"`` is passed explicitly.
    """
    if kwargs:
        unexpected = next(iter(kwargs))
        raise TypeError(f"run_sample_dataset() got an unexpected keyword argument {unexpected!r}")

    with xr.open_dataset(fn) as ds_in:
        ds = ds_in.load()

    options = PotentialIntensityOptions(ck_cd=ck_cd)
    return xr_pi.potential_intensity(
        ds,
        sst="sst",
        msl="msl",
        p=dim,
        t="t",
        mixing_ratio="q",
        options=options,
        diagnostics=diagnostics,
    )


def main(out_dir: str | Path = DATA_DIR) -> None:
    """Run both core and full-diagnostic sample calculations and write NetCDF outputs."""
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    print("Beginning PI computations with tcpyPI v2...")
    raw_ds = run_sample_dataset(SAMPLE_DATA_PATH, diagnostics=False)
    save_dataset(raw_ds, out_path / "raw_sample_output.nc")
    print(f"...saved core outputs to {out_path / 'raw_sample_output.nc'}")

    full_ds = run_sample_dataset(SAMPLE_DATA_PATH, diagnostics=True)
    save_dataset(full_ds, out_path / "full_sample_output.nc")
    print(f"...saved full diagnostic outputs to {out_path / 'full_sample_output.nc'}")


if __name__ == "__main__":
    main()
