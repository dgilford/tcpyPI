# This pyPI script computes PI and associated analyses over the sample dataset.
#
# Created by Daniel Gilford, PhD (daniel.gilford@rutgers.edu)
# Many thanks to Daniel Rothenberg for his assitance optimizing pyPI
#
# Last updated 8/14/2020
#

# setup
import sys
from pathlib import Path

import xarray as xr

# Prefer the local `src/` checkout when running from a repo clone.
_REPO_ROOT = Path(__file__).resolve().parent
_SRC_DIR = _REPO_ROOT / "src"
if _SRC_DIR.is_dir():
    sys.path.insert(0, str(_SRC_DIR))

# load in pyPI modules
from tcpyPI import pi_log_decomposition
from tcpyPI.utilities import pi_diseq_resid, pi_efficiency, specific_humidity_to_mixing_ratio
from tcpyPI.xarray import pi_dataset

# define the sample data locations
datdir = "./data/"
_FN = datdir + "sample_data.nc"


def load_sample(fn=_FN):
    """Open the MERRA-2 2004 sample and add the mixing ratio that tcpyPI expects.

    The sample stores specific humidity ``q`` (g/kg). tcpyPI takes the water-vapor
    mixing ratio, so this adds ``r = q / (1 - q)`` (g/kg) via
    :func:`tcpyPI.utilities.specific_humidity_to_mixing_ratio`.

    Parameters
    ----------
    fn : str
        Path to the sample dataset.

    Returns
    -------
    xarray.Dataset
        The sample with an added ``r`` variable.
    """
    ds = xr.open_dataset(fn)
    r = xr.apply_ufunc(specific_humidity_to_mixing_ratio, ds["q"])
    r.attrs = {
        "standard_name": "humidity_mixing_ratio",
        "long_name": "Water Vapor Mixing Ratio",
        "units": "g/kg",
    }
    return ds.assign(r=r)


def run_sample_dataset(fn, dim="p", CKCD=0.9, outflow_source="cape_star"):
    """Calculate potential intensity over the sample dataset with xarray.

    Parameters
    ----------
    fn : str
        Path to the input dataset (e.g., `data/sample_data.nc`).
    dim : str, default="p"
        Name of the vertical pressure coordinate in `fn`.
    CKCD : float, default=0.9
        Ratio of exchange coefficients (Ck/Cd).
    outflow_source : {"cape_star", "cape_env"}, default="cape_star"
        Which CAPE calculation supplies the outflow temperature and level.

    Returns
    -------
    xarray.Dataset
        Dataset containing PI outputs (`vmax`, `pmin`, `ifl`, `t0`, `otl`) and the
        state variables used in the calculation.
    """

    # open the sample data file
    ds = load_sample(fn)
    # calculate PI over the whole dataset in one whole-field call (tcpyPI.xarray
    # wraps pi_field, a compiled multithreaded generalized ufunc, so no
    # `vectorize=True` per-column Python loop is needed)
    out_ds = pi_dataset(ds, dim=dim, CKCD=CKCD, outflow_source=outflow_source)

    # merge the state data into the same data structure
    out_ds = out_ds.assign(sst=ds.sst, t=ds.t, r=ds.r, msl=ds.msl, lsm=ds.lsm)

    # return the output from pi.py as an xarray data structure
    return out_ds


def run_sample_analyses(ds, CKCD=0.9):
    """Compute analysis diagnostics (including log decomposition) on PI outputs.

    Parameters
    ----------
    ds : xarray.Dataset
        Output from :func:`run_sample_dataset`.
    CKCD : float, default=0.9
        Ratio of exchange coefficients (Ck/Cd).

    Returns
    -------
    xarray.Dataset
        Dataset of diagnostics: `eff`, `diseq`, `lnpi`, `lneff`, `lndiseq`, `lnCKCD`.
    """

    # calculate PI analyses over the whole data set using the xarray universal function
    efficiency = xr.apply_ufunc(
        pi_efficiency,
        ds["sst"] + 273.15,
        ds["t0"],
        input_core_dims=[
            [],
            [],
        ],
        output_core_dims=[
            [],
        ],
        vectorize=True,
    )

    diseq = xr.apply_ufunc(
        pi_diseq_resid,
        ds["vmax"],
        ds["sst"] + 273.15,
        ds["t0"],
        kwargs=dict(CKCD=CKCD),
        input_core_dims=[
            [],
            [],
            [],
        ],
        output_core_dims=[
            [],
        ],
        vectorize=True,
    )

    result = xr.apply_ufunc(
        pi_log_decomposition,
        ds["vmax"],
        ds["sst"] + 273.15,
        ds["t0"],
        kwargs=dict(CKCD=CKCD, sst_units="K"),
        input_core_dims=[
            [],
            [],
            [],
        ],
        output_core_dims=[
            [],
            [],
            [],
            [],
        ],
        vectorize=True,
    )

    lnpi, lneff, lndiseq, lnCKCD = result

    # `lnCKCD` is constant in space/time, but `pi_log_decomposition` broadcasts it to
    # the input shape. Collapse it to a scalar so the output stays compact and
    # robust to input dimensionality.
    lnCKCD_scalar = lnCKCD
    for dim in list(getattr(lnCKCD_scalar, "dims", ())):
        lnCKCD_scalar = lnCKCD_scalar.isel({dim: 0})

    out_ds = xr.Dataset(
        {
            "eff": efficiency,
            "diseq": diseq,
            "lnpi": lnpi,
            "lneff": lneff,
            "lndiseq": lndiseq,
            "lnCKCD": lnCKCD_scalar,
        }
    )

    # add names and units (where applicable)
    out_ds.eff.attrs["standard_name"], out_ds.eff.attrs["units"] = (
        "Tropical Cyclone Efficiency",
        "unitless fraction",
    )
    out_ds.diseq.attrs["standard_name"], out_ds.diseq.attrs["units"] = (
        "Thermodynamic Disequilibrium",
        "J/kg",
    )
    out_ds.lnpi.attrs["standard_name"] = "Natural log(Potential Intensity)"
    out_ds.lneff.attrs["standard_name"] = "Natural log(Tropical Cyclone Efficiency)"
    out_ds.lndiseq.attrs["standard_name"] = "Natural log(Thermodynamic Disequilibrium)"
    out_ds.lnCKCD.attrs["standard_name"], out_ds.lnCKCD.attrs["units"] = (
        "Natural log(Ck/CD)",
        "unitless constant",
    )

    # return the output from pi.py as an xarray data structure
    return out_ds


if __name__ == "__main__":
    # Execute PI analysis over the whole dataset and save the output
    print("Beginning PI computations...")
    ds = run_sample_dataset(_FN)
    ds.to_netcdf(datdir + "raw_sample_output.nc", engine="h5netcdf")
    print("...PI computation complete and saved\n")

    # Perform PI analyses over the whole dataset
    print("Performing PI analyses...")
    ds2 = run_sample_analyses(ds, CKCD=0.9)

    # merge the arrays and save the output
    ds3 = ds.merge(ds2)
    ds3.to_netcdf(datdir + "full_sample_output.nc", engine="h5netcdf")
    del ds, ds2
    print("...PI analyses complete and saved")
    print("pyPI sample run finished!")
