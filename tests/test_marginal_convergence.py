"""Convergence test for an ERA5 column on which the PI iteration cycled (IFL=2).

The column is stored as the original float32 reanalysis values so that the
input is reproduced exactly. (ERA5 hourly data on pressure and single levels,
Hersbach et al. 2020; contains modified Copernicus Climate Change Service
information.)
"""

import numpy as np
import pytest

import tcpyPI

PI_OPTIONS = dict(CKCD=0.9, ascent_flag=0, diss_flag=1, ptop=50, miss_handle=1)

# ERA5 pressure levels (hPa), lowest model level first
ERA5_LEVELS = np.array(
    [
        1000, 975, 950, 925, 900, 875, 850, 825, 800, 775, 750, 700, 650, 600,
        550, 500, 450, 400, 350, 300, 250, 225, 200, 175, 150, 125, 100, 70, 50,
        30, 20, 10, 7, 5, 3, 2, 1,
    ],
    dtype=float,
)

# fmt: off
# Each entry: sea surface temperature (K), surface pressure (Pa), temperature
# (K) and specific humidity (kg/kg) on ERA5_LEVELS, as float32.
ERA5_NONCONVERGENT = {
    # 2020-10-08 17Z, 0.25N 33.50E. The surface pressure is 884 hPa, so the
    # levels from 1000 to 900 hPa are below the surface (extrapolated by ERA5).
    "lake_victoria_2020": dict(
        sst_K=300.88232, sp_Pa=88399.09,
        t_K=[
            304.60162, 303.14505, 301.6533, 300.12738, 298.57364, 297.08292,
            294.66968, 292.60757, 291.6584, 289.90936, 288.02582, 283.76538,
            279.37964, 275.15698, 270.87366, 266.2181, 262.14673, 257.4605,
            251.14597, 243.12207, 233.44626, 227.20564, 220.38445, 212.86723,
            205.10017, 198.11888, 194.38786, 206.66994, 207.99226, 216.1552,
            221.7753, 234.89867, 235.42148, 243.19504, 257.84808, 258.13712,
            266.58237,
        ],
        q=[
            0.015497542, 0.015497392, 0.015497353, 0.01549749, 0.015497576,
            0.014710791, 0.014526941, 0.012977917, 0.009337727, 0.008230185,
            0.007589968, 0.0072264867, 0.006308103, 0.0053250417, 0.00406978,
            0.0028365925, 0.0016924532, 0.0010165552, 0.0007196674,
            0.0003813578, 6.382223e-05, 4.8127593e-05, 3.2456715e-05,
            2.3549335e-05, 1.2281784e-05, 5.2111664e-06, 3.4798163e-06,
            2.9446826e-06, 2.733762e-06, 2.6850082e-06, 2.7310707e-06,
            2.8823242e-06, 2.9637529e-06, 3.0102317e-06, 3.2675498e-06,
            3.4292566e-06, 3.8841704e-06,
        ],
    ),
}
# fmt: on

# (VMAX, PMIN, TO, OTL) with outflow_source="cape_star"
ERA5_EXPECTED = {
    "lake_victoria_2020": (78.8532578175507, 728.8409000400866, 204.79945855446022, 74.56880144964688),
}


def era5_sounding(name):
    """Return ``(SSTC, MSL, P, TC, R)`` in ``pi()`` units for an ERA5 column."""
    column = ERA5_NONCONVERGENT[name]
    t_K = np.array(column["t_K"], dtype=np.float32).astype(np.float64)
    q = np.array(column["q"], dtype=np.float32).astype(np.float64)
    SSTC = float(np.float32(column["sst_K"])) - 273.15
    # the surface pressure stands in for the mean sea level pressure
    MSL = float(np.float32(column["sp_Pa"])) / 100.0
    TC = t_K - 273.15
    # specific humidity (kg/kg) to mixing ratio (g/kg)
    R = q / (1.0 - q) * 1000.0
    return SSTC, MSL, ERA5_LEVELS, TC, R


@pytest.mark.parametrize("name", sorted(ERA5_NONCONVERGENT))
def test_era5_sounding_converges(name):
    # v1.5.0 returns IFL=2 (period-2 cycle)
    SSTC, MSL, P, TC, R = era5_sounding(name)
    vmax, pmin, ifl, to, otl = tcpyPI.pi(SSTC, MSL, P, TC, R, **PI_OPTIONS)
    assert ifl == 1
    np.testing.assert_allclose((vmax, pmin, to, otl), ERA5_EXPECTED[name], rtol=1e-12)

