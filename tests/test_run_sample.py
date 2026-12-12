"""End-to-end tests for ``run_sample.py`` using ``tcpyPI.xarray``."""

from __future__ import annotations

from importlib import util
from pathlib import Path

import numpy as np
import pytest

xr = pytest.importorskip("xarray")

REPO_ROOT = Path(__file__).resolve().parents[1]
SAMPLE_FILE = REPO_ROOT / "data" / "sample_data.nc"
RUN_SAMPLE_PATH = REPO_ROOT / "run_sample.py"


def _load_run_sample_module():
    spec = util.spec_from_file_location("run_sample", RUN_SAMPLE_PATH)
    assert spec is not None and spec.loader is not None
    mod = util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.skipif(not SAMPLE_FILE.exists(), reason="data/sample_data.nc not found")
def test_run_sample_dataset_and_netcdf_round_trip(tmp_path):
    run_sample = _load_run_sample_module()

    raw_ds = run_sample.run_sample_dataset(SAMPLE_FILE, dim="p", ck_cd=0.9, diagnostics=False)
    assert set(raw_ds.data_vars) == {"vmax", "pmin", "t_outflow", "p_outflow", "status"}
    assert raw_ds["status"].dtype == np.uint8
    assert int((raw_ds["status"] < 10).sum()) > 50_000

    full_ds = run_sample.run_sample_dataset(SAMPLE_FILE, dim="p", ck_cd=0.9, diagnostics=True)
    assert {"p_rmw", "cape_star", "efficiency", "disequilibrium", "ln_vmax2", "evaluations"} <= set(
        full_ds.data_vars
    )

    out_nc = tmp_path / "raw_sample_output.nc"
    run_sample.save_dataset(raw_ds.isel(lat=slice(0, 4), lon=slice(0, 4)), out_nc)
    with xr.open_dataset(out_nc) as reloaded:
        xr.testing.assert_allclose(reloaded.load(), raw_ds.isel(lat=slice(0, 4), lon=slice(0, 4)))


@pytest.mark.skipif(not SAMPLE_FILE.exists(), reason="data/sample_data.nc not found")
@pytest.mark.parametrize(
    "name, diagnostics", [("raw_sample_output.nc", False), ("full_sample_output.nc", True)]
)
def test_checked_in_sample_outputs_are_what_run_sample_writes(name, diagnostics):
    """The tracked outputs have the variables, units, descriptions and values of a fresh run."""
    tracked_path = REPO_ROOT / "data" / name
    if not tracked_path.exists():
        pytest.skip(f"data/{name} not found")
    run_sample = _load_run_sample_module()
    fresh = run_sample.run_sample_dataset(SAMPLE_FILE, diagnostics=diagnostics)
    with xr.open_dataset(tracked_path) as ds:
        tracked = ds.load()

    assert list(tracked.data_vars) == list(fresh.data_vars)
    for var in fresh.data_vars:
        assert tracked[var].dims == fresh[var].dims, var
        for key in ("units", "long_name"):
            assert tracked[var].attrs.get(key) == fresh[var].attrs.get(key), (var, key)
    np.testing.assert_array_equal(tracked["status"].values, fresh["status"].values)
    if diagnostics:
        for field in ("solver_tier", "adversarial"):
            xr.testing.assert_identical(tracked[field], fresh[field])
        assert (
            tracked.solver_tier.attrs["flag_meanings"]
            == "not_run ordinary refined global exceptional"
        )
    for var in ("vmax", "pmin", "t_outflow", "p_outflow"):
        np.testing.assert_allclose(
            tracked[var].values, fresh[var].values, rtol=1e-9, atol=0.0, equal_nan=True
        )


def test_run_sample_rejects_unexpected_keyword():
    run_sample = _load_run_sample_module()
    with pytest.raises(TypeError, match="unexpected keyword argument 'outflow_source'"):
        run_sample.run_sample_dataset(SAMPLE_FILE, outflow_source="cape_star")
