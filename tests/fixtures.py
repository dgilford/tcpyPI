"""Independent root-finding and ascent-integration oracle (scipy.optimize.brentq) and fixtures.

The oracle functions here share zero solver or parcel-loop code with ``tcpyPI.solvers``,
``tcpyPI.parcel``, or ``tcpyPI._column``: parcel entropy inversion and the eyewall pressure
root are solved independently with ``scipy.optimize.brentq`` using the scalar thermodynamic
definitions in ``tcpyPI.thermodynamics`` (which are separately cross-checked against ``#107``
via ``tests/data/pr107_merra2_baseline.npz``).
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import NamedTuple

import numpy as np
from scipy.optimize import brentq

from tcpyPI.constants import EMANUEL_THERMO, ThermoConstants
from tcpyPI.thermodynamics import (
    boiling_temperature,
    density_temperature,
    latent_heat,
    mixing_ratio,
    saturation_vapor_pressure,
    total_entropy,
    vapor_pressure,
)


class SoundingFixture(NamedTuple):
    """Canonical SI sounding fixture (``K``, ``Pa``, ``kg/kg``)."""

    name: str
    sst: float
    msl: float
    p: np.ndarray
    t: np.ndarray
    r: np.ndarray


def _from_legacy_table(
    name: str, sstc: float, msl_hpa: float, table: list[list[float]]
) -> SoundingFixture:
    arr = np.asarray(table, dtype=np.float64)
    return SoundingFixture(
        name=name,
        sst=float(sstc) + 273.15,
        msl=float(msl_hpa) * 100.0,
        p=arr[:, 0] * 100.0,
        t=arr[:, 1] + 273.15,
        r=arr[:, 2] * 1e-3,
    )


ERA5_LEVELS_PA = (
    np.array(
        [
            1000,
            975,
            950,
            925,
            900,
            875,
            850,
            825,
            800,
            775,
            750,
            700,
            650,
            600,
            550,
            500,
            450,
            400,
            350,
            300,
            250,
            225,
            200,
            175,
            150,
            125,
            100,
            70,
            50,
            30,
            20,
            10,
            7,
            5,
            3,
            2,
            1,
        ],
        dtype=np.float64,
    )
    * 100.0
)


def _from_era5(
    name: str, sst_k: float, sp_pa: float, t_k: list[float], q: list[float]
) -> SoundingFixture:
    t_arr = np.array(t_k, dtype=np.float32).astype(np.float64)
    q_arr = np.array(q, dtype=np.float32).astype(np.float64)
    return SoundingFixture(
        name=name,
        sst=float(np.float32(sst_k)),
        msl=float(np.float32(sp_pa)),
        p=ERA5_LEVELS_PA.copy(),
        t=t_arr,
        r=q_arr / (1.0 - q_arr),
    )


# fmt: off
SOUNDING_FIXTURES: dict[str, SoundingFixture] = {
    "example": _from_legacy_table(
        "example", 30.0, 1010.0,
        [
            [1000, 28, 18], [975, 25, 18], [950, 24, 16], [925, 23, 13],
            [900, 22, 12], [875, 20, 11], [850, 19, 10], [825, 18, 10],
            [800, 16, 9], [775, 15, 8], [750, 13, 7], [700, 11, 4],
            [650, 8, 3], [600, 5, 1.7], [550, 2, 1.2], [500, -2, 1.7],
            [450, -6, 0.7], [400, -11, 0.2], [350, -18, 0.15], [300, -27, 0.10],
            [250, -37, 0.11], [225, -43, 0.08], [200, -49, 0.05], [175, -57, 0.03],
            [150, -65, 0.014], [125, -73, 0.005], [100, -79, 0.003], [70, -73, 0.002],
            [50, -64, 0.002],
        ],
    ),
    "arabian_sea": _from_legacy_table(
        "arabian_sea", 27.62, 1010.16,
        [
            [1000.0, 27.17, 11.9037], [975.0, 28.39, 6.7599], [950.0, 28.88, 4.1026],
            [925.0, 28.16, 3.3636], [900.0, 26.61, 3.29], [875.0, 24.79, 3.2292],
            [850.0, 22.85, 3.2997], [825.0, 20.78, 3.515], [800.0, 18.63, 3.6806],
            [775.0, 16.42, 3.7024], [750.0, 14.16, 3.5836], [725.0, 11.83, 3.3764],
            [700.0, 9.51, 3.0703], [650.0, 5.22, 2.2181], [600.0, 1.63, 1.1615],
            [550.0, -2.19, 0.6009], [500.0, -6.66, 0.473], [450.0, -11.63, 0.374],
            [400.0, -17.33, 0.3345], [350.0, -24.07, 0.2567], [300.0, -31.8, 0.1427],
            [250.0, -41.04, 0.0751], [200.0, -51.63, 0.0305], [150.0, -65.34, 0.0104],
            [100.0, -78.64, 0.0021], [70.0, -79.41, 0.0024], [50.0, -69.62, 0.0026],
            [40.0, -63.79, 0.0027], [30.0, -58.28, 0.0027], [20.0, -51.81, 0.0028],
            [10.0, -41.54, 0.0031],
        ],
    ),
    "black_sea": _from_legacy_table(
        "black_sea", 20.51, 1018.81,
        [
            [1000.0, 17.68, 8.8073], [975.0, 16.44, 7.8708], [950.0, 15.02, 7.4699],
            [925.0, 13.64, 6.985], [900.0, 12.41, 6.455], [875.0, 11.09, 6.0506],
            [850.0, 9.83, 5.5673], [825.0, 8.57, 4.9546], [800.0, 7.39, 4.3265],
            [775.0, 6.06, 3.8513], [750.0, 4.65, 3.4322], [725.0, 3.2, 2.9884],
            [700.0, 1.71, 2.5357], [650.0, -1.51, 1.9899], [600.0, -5.3, 1.5573],
            [550.0, -9.65, 1.1423], [500.0, -14.49, 0.8354], [450.0, -19.92, 0.6208],
            [400.0, -26.43, 0.4179], [350.0, -33.69, 0.2529], [300.0, -41.73, 0.1358],
            [250.0, -49.59, 0.065], [200.0, -54.46, 0.0267], [150.0, -55.76, 0.0072],
            [100.0, -58.47, 0.0031], [70.0, -58.34, 0.0027], [50.0, -57.57, 0.0028],
            [40.0, -56.86, 0.0029], [30.0, -54.41, 0.003], [20.0, -50.38, 0.0031],
            [10.0, -43.0, 0.0034],
        ],
    ),
    "subpolar_55s": _from_legacy_table(
        "subpolar_55s", 7.54, 1005.0,
        [
            [1000.0, 6.92, 5.5282], [975.0, 6.3, 5.6225], [950.0, 5.1, 5.5152],
            [925.0, 3.78, 5.2711], [900.0, 2.55, 4.9444], [875.0, 1.83, 4.5559],
            [850.0, 1.05, 4.1817], [825.0, 0.2, 3.8001], [800.0, -0.56, 3.4001],
            [775.0, -1.4, 3.0324], [750.0, -2.4, 2.7354], [725.0, -3.63, 2.4676],
            [700.0, -5.04, 2.1945], [650.0, -8.02, 1.6923], [600.0, -11.62, 1.2356],
            [550.0, -15.93, 0.9181], [500.0, -20.96, 0.6881], [450.0, -26.57, 0.487],
            [400.0, -32.8, 0.3162], [350.0, -39.69, 0.1848], [300.0, -46.55, 0.0938],
            [250.0, -51.33, 0.0409], [200.0, -51.83, 0.0172], [150.0, -50.88, 0.0055],
            [100.0, -53.09, 0.003], [70.0, -53.18, 0.0028], [50.0, -52.91, 0.003],
            [40.0, -53.0, 0.0031], [30.0, -52.62, 0.0032], [20.0, -50.93, 0.0033],
            [10.0, -46.35, 0.0036],
        ],
    ),
    "problematic_1995": _from_legacy_table(
        "problematic_1995", 25.267, 1012.9,
        [
            [1000.0, 20.266, 9.65], [975.0, 18.11, 9.517], [950.0, 15.978, 9.459],
            [925.0, 13.94, 9.205], [900.0, 12.576, 7.784], [875.0, 11.213, 6.561],
            [850.0, 9.669, 5.952], [825.0, 8.084, 5.517], [800.0, 6.516, 4.976],
            [775.0, 4.993, 4.332], [750.0, 4.374, 3.102], [700.0, 4.93, 1.207],
            [650.0, 1.852, 1.521], [600.0, -2.047, 1.263], [550.0, -6.917, 0.857],
            [500.0, -13.015, 0.556], [450.0, -19.698, 0.33], [400.0, -26.881, 0.211],
            [350.0, -34.178, 0.104], [300.0, -42.822, 0.073], [250.0, -51.573, 0.037],
            [225.0, -54.68, 0.027], [200.0, -57.207, 0.018], [175.0, -58.943, 0.01],
            [150.0, -60.751, 0.005], [125.0, -63.255, 0.004], [100.0, -63.277, 0.003],
            [70.0, -61.5, 0.003], [50.0, -58.453, 0.003], [30.0, -53.327, 0.003],
            [20.0, -50.156, 0.003], [10.0, -46.602, 0.003], [7.0, -42.283, 0.003],
            [5.0, -35.389, 0.003], [3.0, -22.349, 0.003], [2.0, -14.944, 0.004],
            [1.0, -11.886, 0.004],
        ],
    ),
    "control_1995": _from_legacy_table(
        "control_1995", 25.292, 1011.4,
        [
            [1000.0, 21.326, 11.215], [975.0, 19.192, 11.011], [950.0, 17.315, 10.556],
            [925.0, 15.676, 9.931], [900.0, 14.286, 8.639], [875.0, 12.957, 7.58],
            [850.0, 11.495, 6.97], [825.0, 10.019, 6.439], [800.0, 8.575, 5.734],
            [775.0, 6.993, 5.198], [750.0, 5.373, 4.752], [700.0, 3.13, 3.122],
            [650.0, 0.534, 2.562], [600.0, -2.573, 1.442], [550.0, -6.616, 0.865],
            [500.0, -12.233, 0.61], [450.0, -18.954, 0.42], [400.0, -26.098, 0.292],
            [350.0, -33.337, 0.184], [300.0, -40.639, 0.112], [250.0, -49.373, 0.057],
            [225.0, -52.236, 0.03], [200.0, -55.706, 0.017], [175.0, -57.323, 0.01],
            [150.0, -60.084, 0.005], [125.0, -65.224, 0.004], [100.0, -65.651, 0.003],
            [70.0, -63.457, 0.003], [50.0, -59.522, 0.003], [30.0, -53.504, 0.003],
            [20.0, -49.926, 0.003], [10.0, -45.925, 0.003], [7.0, -41.476, 0.003],
            [5.0, -34.68, 0.003], [3.0, -23.495, 0.003], [2.0, -16.575, 0.004],
            [1.0, -12.898, 0.004],
        ],
    ),
    "francine_issue77": _from_legacy_table(
        "francine_issue77", 28.20263671875, 1014.9654541015625,
        [
            [1000.0, 25.260956, 1.0783693e01], [975.0, 23.078949, 1.0704287e01],
            [950.0, 20.881561, 1.0680210e01], [925.0, 18.652649, 1.0617845e01],
            [900.0, 16.615143, 1.0320683e01], [875.0, 14.63147, 9.8811483e00],
            [850.0, 12.794586, 9.1884289e00], [825.0, 11.79306, 7.1884680e00],
            [800.0, 11.01236, 5.6963191e00], [775.0, 10.847565, 3.5568204e00],
            [750.0, 10.354492, 1.5912720e00], [700.0, 7.807007, 1.0433695e00],
            [650.0, 5.473297, 5.9723043e-01], [600.0, 2.5278625, 4.3974420e-01],
            [550.0, -1.532135, 4.8722979e-01], [500.0, -7.3142395, 5.8590513e-01],
            [450.0, -13.635345, 4.5599860e-01], [400.0, -20.613602, 3.1293562e-01],
            [350.0, -28.588928, 1.9222400e-01], [300.0, -37.270096, 9.7611703e-02],
            [250.0, -45.40825, 3.3851895e-02], [225.0, -50.047455, 2.4188591e-02],
            [200.0, -54.84575, 1.9636340e-02], [175.0, -59.173737, 1.3214327e-02],
            [150.0, -62.878662, 7.2453087e-03], [125.0, -65.78009, 4.3027173e-03],
            [100.0, -69.30669, 3.7014042e-03], [70.0, -65.512024, 2.9414182e-03],
            [50.0, -60.76361, 2.7806845e-03], [30.0, -55.100464, 2.8306348e-03],
            [20.0, -51.38333, 2.9053832e-03], [10.0, -43.95462, 2.9848625e-03],
            [7.0, -39.709717, 3.0779461e-03], [5.0, -33.193268, 3.1315640e-03],
            [3.0, -21.576843, 3.2939769e-03], [2.0, -15.402496, 3.3872949e-03],
            [1.0, -13.186676, 3.7360021e-03],
        ],
    ),
    "central_pacific_1989": _from_era5(
        "central_pacific_1989", 299.36884, 101193.95,
        [
            296.63678, 294.93802, 293.95267, 293.00214, 291.72607, 290.5825,
            289.51813, 288.58063, 287.6142, 286.3197, 284.75958, 281.54135,
            278.81754, 275.08777, 270.8564, 267.65408, 264.65234, 258.83185,
            252.03818, 242.97697, 231.84964, 225.5806, 219.0816, 211.51584,
            204.06638, 196.79105, 198.25488, 204.71303, 213.52797, 217.58818,
            224.28955, 230.53043, 232.59085, 244.08783, 252.3309, 259.38004,
            259.58774,
        ],
        [
            0.016861273, 0.015997678, 0.015241321, 0.014886261, 0.014476668,
            0.013868488, 0.012951099, 0.011745021, 0.009947871, 0.0086536985,
            0.007831676, 0.0063225836, 0.0047964975, 0.006270485, 0.0045419266,
            0.00043373043, 8.751033e-05, 0.0001464705, 9.104586e-05,
            0.00018796755, 0.000219969, 8.6545e-05, 6.658155e-05, 2.4215431e-05,
            8.537129e-06, 4.7546155e-06, 4.1573417e-06, 3.0772717e-06,
            2.613143e-06, 2.6834016e-06, 2.7863548e-06, 2.8811878e-06,
            2.9849111e-06, 3.1070292e-06, 3.2636203e-06, 3.4106201e-06,
            3.6664553e-06,
        ],
    ),
    "south_pacific_1989": _from_era5(
        "south_pacific_1989", 299.41806, 101528.695,
        [
            296.95993, 294.81363, 292.89594, 291.92685, 290.54868, 289.16104,
            287.64066, 286.19806, 284.73114, 283.23038, 281.83746, 278.97665,
            276.1153, 275.71606, 272.7935, 268.3397, 263.07904, 256.4134,
            248.88693, 239.19034, 228.3537, 223.48187, 217.6498, 211.57585,
            205.29636, 198.44315, 197.357, 203.74597, 212.66241, 217.95642,
            225.10211, 229.25357, 238.46503, 245.94687, 261.95428, 263.6898,
            266.10196,
        ],
        [
            0.014456074, 0.014385331, 0.013551976, 0.011406273, 0.010357602,
            0.009362999, 0.00858062, 0.007794221, 0.007293287, 0.0069760606,
            0.006462749, 0.005339072, 0.0025679374, 0.00015659723,
            0.000121832825, 7.891399e-05, 7.2864816e-05, 8.183427e-05,
            9.8719844e-05, 0.00022512439, 0.00010324131, 4.2792213e-05,
            3.8096332e-05, 2.0141026e-05, 8.706916e-06, 5.272902e-06,
            3.916589e-06, 2.8960437e-06, 2.6342257e-06, 2.6957e-06,
            2.7932447e-06, 3.0006029e-06, 3.2580922e-06, 3.5284959e-06,
            3.7827185e-06, 3.826476e-06, 3.878827e-06,
        ],
    ),
    "south_atlantic_2016": _from_era5(
        "south_atlantic_2016", 301.63303, 101880.02,
        [
            298.70184, 296.52502, 294.3039, 292.05777, 289.77267, 288.43686,
            287.29913, 288.11108, 287.46252, 286.15698, 284.68286, 282.45834,
            281.48383, 277.93536, 273.4242, 269.19623, 264.03973, 257.24066,
            249.29358, 240.02072, 229.11148, 224.4949, 218.78798, 212.62314,
            206.53203, 200.69948, 196.40283, 198.2947, 204.62094, 214.64896,
            221.88748, 231.59935, 233.69484, 238.91527, 246.05121, 263.26022,
            255.94182,
        ],
        [
            0.01308349, 0.012912904, 0.012797834, 0.012670437, 0.012100806,
            0.009429342, 0.007906681, 0.0036216965, 0.0014597531, 0.0013430892,
            0.0012919642, 0.0011769822, 0.0011785002, 0.0010939608,
            0.00069504324, 0.0002800331, 9.647221e-05, 6.6447305e-05,
            7.8108045e-05, 0.00029004988, 0.00016197594, 3.6446334e-05,
            1.6898222e-05, 1.3640325e-05, 6.7689457e-06, 4.584415e-06,
            3.0799613e-06, 2.3847022e-06, 2.69128e-06, 2.7280184e-06,
            2.7005021e-06, 2.7272183e-06, 2.8674842e-06, 2.9045618e-06,
            3.148892e-06, 3.468202e-06, 3.850648e-06,
        ],
    ),
    "lake_victoria_2020": _from_era5(
        "lake_victoria_2020", 300.88232, 88399.09,
        [
            304.60162, 303.14505, 301.6533, 300.12738, 298.57364, 297.08292,
            294.66968, 292.60757, 291.6584, 289.90936, 288.02582, 283.76538,
            279.37964, 275.15698, 270.87366, 266.2181, 262.14673, 257.4605,
            251.14597, 243.12207, 233.44626, 227.20564, 220.38445, 212.86723,
            205.10017, 198.11888, 194.38786, 206.66994, 207.99226, 216.1552,
            221.7753, 234.89867, 235.42148, 243.19504, 257.84808, 258.13712,
            266.58237,
        ],
        [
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

SOUNDING_FIXTURES["zero_pi_no_buoyancy"] = SOUNDING_FIXTURES["example"]._replace(
    name="zero_pi_no_buoyancy",
    sst=275.0,
)
_r_subcrit = SOUNDING_FIXTURES["example"].r.copy()
_r_subcrit[0] = 0.0235
SOUNDING_FIXTURES["zero_pi_subcritical"] = SOUNDING_FIXTURES["example"]._replace(
    name="zero_pi_subcritical",
    sst=299.0,
    r=_r_subcrit,
)


def hybrid_grid(xr, *, p_name="PMID", p_attrs=None, lev_attrs=None, time=False):
    """Two sites on hybrid levels whose pressures differ, with a nominal ``lev`` axis in hPa."""
    fx = SOUNDING_FIXTURES["example"]
    ps = np.array([100_000.0, 90_000.0])
    field = ps[:, None] * (fx.p / 100_000.0)[None, :]
    dims = ("time", "site", "lev") if time else ("site", "lev")
    repeats = (3, 2, 1) if time else (2, 1)
    if p_attrs is None:
        p_attrs = {"units": "Pa", "standard_name": "air_pressure"}
    if lev_attrs is None:
        lev_attrs = {"units": "hPa", "formula_terms": "a: hyam b: hybm p0: P0 ps: PS"}
    coords = {"lev": ("lev", fx.p / 100.0, lev_attrs)}
    if time:
        coords["time"] = ("time", np.array(["2020-01-01", "2020-01-02", "2020-01-03"], "M8[ns]"))
    return xr.Dataset(
        data_vars={
            "sst": ("site", [fx.sst, fx.sst], {"units": "K"}),
            "msl": ("site", [fx.msl, fx.msl], {"units": "Pa"}),
            "t": (dims, np.tile(fx.t, repeats), {"units": "K"}),
            "q": (dims, np.tile(fx.r, repeats), {"units": "kg/kg"}),
            p_name: (("site", "lev"), field, p_attrs),
        },
        coords=coords,
    )


def deep_stratosphere_sounding() -> SoundingFixture:
    """Tropical troposphere under a 195 K isothermal stratosphere up to 0.5 hPa (SST unset)."""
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
    return SoundingFixture(
        name="deep_stratosphere",
        sst=math.nan,
        msl=101_000.0,
        p=np.concatenate([p_trop, p_strat]) * 100.0,
        t=np.concatenate([t_trop, np.full_like(p_strat, 195.0)]),
        r=np.concatenate([r_trop, np.full_like(p_strat, 2e-6)]),
    )


def buoyancy_profile_sounding(
    name: str,
    p: np.ndarray,
    buoyancy: np.ndarray,
    *,
    p_tie: float,
    r_surface: float,
    t_surface: float,
) -> SoundingFixture:
    """Dry-aloft sounding whose density temperature is ``buoyancy`` K below a saturated parcel's.

    The reference parcel is saturated at 305 K and ``p_tie``, so hand-shaped buoyancy layers (cap,
    inhibition, deep plume) make the eyewall residual sawtooth or bistable on demand. The surface
    level is overwritten with ``(t_surface, r_surface)``; ``sst`` is 305 K and ``msl`` 1010 hPa.
    """
    from tcpyPI.solvers import solve_saturated_temperature  # kept out of the oracle's imports

    sst_ref = 305.0
    es_ref = saturation_vapor_pressure(sst_ref, EMANUEL_THERMO)
    r_ref = EMANUEL_THERMO.eps * es_ref / (p_tie - es_ref)
    s_ref = total_entropy(sst_ref, r_ref, p_tie, EMANUEL_THERMO)
    tv_par = np.empty_like(p)
    for j, pj in enumerate(p):
        tj, rj, _ = solve_saturated_temperature(s_ref, float(pj), r_ref, 260.0, EMANUEL_THERMO)
        tv_par[j] = density_temperature(tj, r_ref, rj, EMANUEL_THERMO)
    r_env = np.zeros_like(p)
    r_env[0] = r_surface
    t_env = (tv_par - buoyancy) / ((1.0 + r_env / EMANUEL_THERMO.eps) / (1.0 + r_env))
    t_env[0] = t_surface
    return SoundingFixture(name, sst_ref, 101_000.0, p, t_env, r_env)


def capped_bistable_sounding() -> SoundingFixture:
    """CIN-capped 55-level sounding with a shallow and a deep equilibrium at large ``ck_cd``."""
    p = np.geomspace(1000.0, 50.0, 55) * 100.0
    buoyancy = np.where(p >= 45_000.0, -9.0, np.where(p >= 14_000.0, 4.2, -25.0))
    buoyancy = np.where(p >= 65_000.0, 18.0, buoyancy)
    return buoyancy_profile_sounding(
        "capped_bistable", p, buoyancy, p_tie=95_000.0, r_surface=0.017, t_surface=299.0
    )


def corpus_sounding(entry_id: str) -> SoundingFixture:
    """Load a specific-humidity entry of ``tests/data/exotic_soundings.json`` as an SI fixture."""
    corpus_path = Path(__file__).parent / "data" / "exotic_soundings.json"
    entries = json.loads(corpus_path.read_text(encoding="utf-8"))["entries"]
    entry = next(e for e in entries if e["id"] == entry_id)
    assert entry["humidity_kind"] == "specific_humidity"
    q = np.asarray(entry["humidity"], dtype=np.float64)
    return SoundingFixture(
        name=entry_id,
        sst=float(entry["sst_k"]),
        msl=float(entry["msl_pa"]),
        p=np.asarray(entry["p_pa"], dtype=np.float64),
        t=np.asarray(entry["t_k"], dtype=np.float64),
        r=q / (1.0 - q),
    )


def solve_all_fixtures() -> list[dict[str, object]]:
    """Solve every fixture under two option sets and return JSON-serializable result rows.

    Shared by both sides of the pure-Python parity test: the test process and its
    ``TCPYPI_DISABLE_NUMBA=1`` subprocess each call it and the rows are compared.
    """
    from tcpyPI import PotentialIntensityOptions, potential_intensity

    opt_sets = [
        PotentialIntensityOptions(),
        PotentialIntensityOptions(pseudo_adiabatic=True, ck_cd=1.5),
    ]
    rows: list[dict[str, object]] = []
    for opt_idx, opts in enumerate(opt_sets):
        for name in sorted(SOUNDING_FIXTURES):
            fx = SOUNDING_FIXTURES[name]
            res = potential_intensity(
                sst=fx.sst,
                msl=fx.msl,
                p=fx.p,
                t=fx.t,
                mixing_ratio=fx.r,
                options=opts,
                diagnostics=True,
            )
            assert res.diagnostics is not None
            rows.append(
                {
                    "opt_idx": opt_idx,
                    "name": name,
                    "vmax": float(res.vmax),
                    "pmin": float(res.pmin),
                    "t_outflow": float(res.t_outflow),
                    "p_outflow": float(res.p_outflow),
                    "status": int(res.status),
                    "p_rmw": float(res.diagnostics.p_rmw),
                    "evaluations": int(res.diagnostics.evaluations),
                    "multiple_equilibria": bool(res.diagnostics.multiple_equilibria),
                }
            )
    return rows


def oracle_lift_parcel(
    tp: float,
    rp: float,
    pp: float,
    p: np.ndarray,
    t: np.ndarray,
    r: np.ndarray,
    *,
    pseudo_adiabatic: bool = False,
    p_top: float = 5000.0,
    thermo: ThermoConstants = EMANUEL_THERMO,
) -> tuple[float, float, float]:
    """Independent ``scipy.optimize.brentq`` reference implementation of CAPE."""
    keep = p >= p_top
    p_k = p[keep]
    t_k = t[keep]
    r_k = r[keep]
    log_p = np.log(p_k)
    tv_env = np.array(
        [density_temperature(t_k[i], r_k[i], r_k[i], thermo) for i in range(len(p_k))]
    )

    above = np.where(p_k <= pp)[0]
    if above.size == 0:
        return 0.0, math.nan, math.nan
    jmin = int(above[0])

    s_target = total_entropy(tp, rp, pp, thermo)
    log_pp = math.log(pp)

    tv_pp = float(tv_env[jmin])
    t_lower = float(t_k[jmin])
    if jmin > 0:
        w = (log_pp - log_p[jmin]) / (log_p[jmin - 1] - log_p[jmin])
        tv_pp += w * float(tv_env[jmin - 1] - tv_env[jmin])
        t_lower += w * float(t_k[jmin - 1] - t_k[jmin])

    def _equilibrium(pj: float) -> tuple[float, float]:
        """Temperature and vapor of the state with the parcel's entropy and water at ``pj``."""
        ev_j = vapor_pressure(rp, pj, thermo)
        log_er = math.log(ev_j / thermo.es0)
        t_sat = thermo.bolton_b * log_er / (thermo.bolton_a - log_er) + thermo.t_freeze
        s_sat = (
            (thermo.cpd + rp * thermo.cl) * math.log(t_sat)
            - thermo.rd * math.log(pj - ev_j)
            + latent_heat(t_sat, thermo) * rp / t_sat
        )
        if s_target >= s_sat:
            if abs(s_target - s_sat) <= 1e-14:
                return t_sat, rp

            def _unsat_res(tx: float) -> float:
                return total_entropy(tx, rp, pj, thermo) - s_target

            hi = max(tp, t_sat) + 50.0
            return float(brentq(_unsat_res, t_sat, hi, xtol=1e-14, rtol=1e-14)), rp

        def _sat_res(tx: float) -> float:
            es = saturation_vapor_pressure(tx, thermo)
            rs = mixing_ratio(es, pj, thermo)
            return (
                (thermo.cpd + rp * thermo.cl) * math.log(tx)
                - thermo.rd * math.log(pj - es)
                + latent_heat(tx, thermo) * rs / tx
                - s_target
            )

        hi = min(t_sat, boiling_temperature(pj, thermo) - 1e-7)
        tg = float(brentq(_sat_res, 30.0, hi, xtol=1e-14, rtol=1e-14))
        return tg, mixing_ratio(saturation_vapor_pressure(tg, thermo), pj, thermo)

    # A supersaturated launch is replaced by its equilibrium state, like a level above it.
    if rp > 0.0 and vapor_pressure(rp, pp, thermo) > saturation_vapor_pressure(tp, thermo) * (
        1.0 + 1e-14
    ):
        t_launch, r_vap_launch = _equilibrium(pp)
    else:
        t_launch = tp
        r_vap_launch = rp

    rtot_launch = r_vap_launch if pseudo_adiabatic else rp
    b_lower = density_temperature(t_launch, rtot_launch, r_vap_launch, thermo) - tv_pp
    log_p_lower = log_pp
    work = 0.0
    cape_max = 0.0
    tob = math.nan
    lnb = math.nan

    for j in range(jmin, len(p_k)):
        pj = float(p_k[j])
        if pj == pp:
            tg, rg = t_launch, r_vap_launch
        elif rp == 0.0:
            tg = tp * (pj / pp) ** (thermo.rd / thermo.cpd)
            rg = 0.0
        else:
            tg, rg = _equilibrium(pj)

        rtot = rg if pseudo_adiabatic else rp
        b_upper = density_temperature(tg, rtot, rg, thermo) - float(tv_env[j])
        depth = log_p_lower - float(log_p[j])

        if b_lower > 0.0 and b_upper <= 0.0:
            frac = b_lower / (b_lower - b_upper)
            peak = work + 0.5 * thermo.rd * depth * frac * b_lower
            if peak > cape_max:
                cape_max = peak
                lnb = pj * math.exp((1.0 - frac) * depth)
                tob = t_lower + frac * (float(t_k[j]) - t_lower)

        work += 0.5 * thermo.rd * depth * (b_lower + b_upper)
        log_p_lower = float(log_p[j])
        b_lower = b_upper
        t_lower = float(t_k[j])

    if b_lower > 0.0 and work > cape_max:
        cape_max = work
        tob = t_lower
        lnb = float(p_k[-1])

    return cape_max, tob, lnb


def oracle_potential_intensity(
    fixture: SoundingFixture,
    *,
    ck_cd: float = 0.9,
    pseudo_adiabatic: bool = False,
    dissipative_heating: bool = True,
    wind_reduction: float = 0.8,
    eye_exponent: float = 2.0,
    p_top: float = 5000.0,
    thermo: ThermoConstants = EMANUEL_THERMO,
    bracket: tuple[float, float] | None = None,
) -> tuple[float, float, float, float, float]:
    """Independent ``scipy.optimize.brentq`` reference implementation of PI."""
    sst = fixture.sst
    msl = fixture.msl
    p = fixture.p
    t = fixture.t
    r = fixture.r

    cape_a, _, _ = oracle_lift_parcel(
        t[0], r[0], p[0], p, t, r, pseudo_adiabatic=pseudo_adiabatic, p_top=p_top, thermo=thermo
    )
    es_sst = saturation_vapor_pressure(sst, thermo)
    ev0 = vapor_pressure(r[0], msl, thermo)
    tv0 = density_temperature(t[0], r[0], r[0], thermo)

    def _eval(pm: float) -> tuple[float, float, float, float, float, float, float]:
        pp = min(pm, float(p[0]))
        rm = mixing_ratio(ev0, pp, thermo)
        cape_m, _, _ = oracle_lift_parcel(
            t[0], rm, pp, p, t, r, pseudo_adiabatic=pseudo_adiabatic, p_top=p_top, thermo=thermo
        )
        rs = mixing_ratio(es_sst, pp, thermo)
        cape_s, to, lnb = oracle_lift_parcel(
            sst, rs, pp, p, t, r, pseudo_adiabatic=pseudo_adiabatic, p_top=p_top, thermo=thermo
        )
        if not dissipative_heating:
            rat = 1.0
        elif math.isnan(to):
            rat = sst / float(t[0])
        else:
            rat = sst / to
        tv_av = 0.5 * (tv0 + density_temperature(sst, rs, rs, thermo))
        cat = max(0.0, (cape_m - cape_a) + 0.5 * ck_cd * rat * (cape_s - cape_m))
        g = msl * math.exp(-cat / (thermo.rd * tv_av))
        return g - pm, cape_s, cape_m, rat, tv_av, to, lnb

    f_msl = _eval(msl)[0]
    if bracket is not None:
        p_rmw = float(
            brentq(lambda pm: _eval(pm)[0], bracket[0], bracket[1], xtol=1e-11, rtol=1e-13)
        )
    elif abs(f_msl) <= 1e-12:
        p_rmw = msl
    else:
        lo = msl
        while _eval(lo)[0] < 0.0:
            lo *= 0.9
        p_rmw = float(brentq(lambda pm: _eval(pm)[0], lo, msl, xtol=1e-11, rtol=1e-13))

    _, cape_s, cape_m, rat, tv_av, to, lnb = _eval(p_rmw)
    eye_fac = 0.5 * (1.0 + 1.0 / eye_exponent)
    cat_eye = max(0.0, (cape_m - cape_a) + eye_fac * ck_cd * rat * (cape_s - cape_m))
    pmin = msl * math.exp(-cat_eye / (thermo.rd * tv_av))
    vmax = wind_reduction * math.sqrt(ck_cd * rat * max(0.0, cape_s - cape_m))
    return vmax, pmin, to, lnb, p_rmw
