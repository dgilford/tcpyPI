"""Shared fixtures: the MERRA-2 sample with the mixing ratio tcpyPI expects."""

import os
from importlib import util

import pytest

DATA_FILE = os.path.join("data", "sample_data.nc")


def _load_sample():
    spec = util.spec_from_file_location("run_sample", "run_sample.py")
    module = util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.load_sample(DATA_FILE)


@pytest.fixture
def sample_ds():
    """The sample dataset with ``r`` (g/kg) converted from specific humidity ``q``."""
    pytest.importorskip("xarray")
    return _load_sample()


@pytest.fixture
def sample_nc(tmp_path, sample_ds):
    """Path to a netCDF copy of ``sample_ds`` (input for file-based tools)."""
    path = tmp_path / "sample_with_r.nc"
    sample_ds.to_netcdf(path, engine="h5netcdf")
    return str(path)
