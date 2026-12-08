"""Tests for private solver-tolerance knobs in pi(), cape(), and solve_temperature_from_entropy()."""

import numpy as np
import pytest

from tcpyPI import cape, constants, pi, utilities
from tcpyPI.pi import solve_temperature_from_entropy

SAMPLE_SOUNDING = np.array(
    [
        [1000.0, 28.0, 18.0],
        [975.0, 25.0, 18.0],
        [950.0, 24.0, 16.0],
        [925.0, 23.0, 13.0],
        [900.0, 22.0, 12.0],
        [875.0, 20.0, 11.0],
        [850.0, 19.0, 10.0],
        [825.0, 18.0, 10.0],
        [800.0, 16.0, 9.0],
        [775.0, 15.0, 8.0],
        [750.0, 13.0, 7.0],
        [700.0, 11.0, 4.0],
        [650.0, 8.0, 3.0],
        [600.0, 5.0, 1.7],
        [550.0, 2.0, 1.2],
        [500.0, -2.0, 1.7],
        [450.0, -6.0, 0.7],
        [400.0, -11.0, 0.2],
        [350.0, -18.0, 0.15],
        [300.0, -27.0, 0.10],
        [250.0, -37.0, 0.11],
        [225.0, -43.0, 0.08],
        [200.0, -49.0, 0.05],
        [175.0, -57.0, 0.03],
        [150.0, -65.0, 0.014],
        [125.0, -73.0, 0.005],
        [100.0, -79.0, 0.003],
        [70.0, -73.0, 0.002],
        [50.0, -64.0, 0.002],
    ]
)


def test_default_tolerances_are_bit_identical():
    p = SAMPLE_SOUNDING[:, 0]
    tc = SAMPLE_SOUNDING[:, 1]
    r = SAMPLE_SOUNDING[:, 2]

    default_out = pi(30.0, 1010.0, p, tc, r)
    explicit_out = pi(
        30.0,
        1010.0,
        p,
        tc,
        r,
        _pm_tol=0.5,
        _np_max=200,
        _sat_t_tol=0.001,
        _unsat_t_tol=1e-10,
        _cape_max_iter=500,
    )
    assert default_out == explicit_out


def test_private_pi_knobs_are_keyword_only():
    p = SAMPLE_SOUNDING[:, 0]
    tc = SAMPLE_SOUNDING[:, 1]
    r = SAMPLE_SOUNDING[:, 2]

    with pytest.raises(TypeError):
        pi(30.0, 1010.0, p, tc, r, 0.9, 0, 1, 0.8, 50, 1, 1e-8)


def test_tightening_tolerances_drives_entropy_and_pi_residuals_to_float64():
    p = SAMPLE_SOUNDING[:, 0]
    tc = SAMPLE_SOUNDING[:, 1]
    r = SAMPLE_SOUNDING[:, 2]

    # 1. Saturated entropy solver residual shrinks with _tol -> 0
    s_target = 4000.0
    p_lvl = 850.0
    rp = 0.014
    tg_coarse, rg_coarse, ifl_c = solve_temperature_from_entropy(s_target, p_lvl, rp, 290.0)
    tg_tight, rg_tight, ifl_t = solve_temperature_from_entropy(
        s_target, p_lvl, rp, 290.0, _tol=1e-12
    )
    assert ifl_c == 1 and ifl_t == 1

    def _sat_entropy(tg, rg):
        alv = utilities.Lv(tg - 273.15)
        em = utilities.ev(rg, p_lvl)
        return (
            (constants.CPD + rp * constants.CL) * np.log(tg)
            - constants.RD * np.log(p_lvl - em)
            + alv * rg / tg
        )

    assert abs(_sat_entropy(tg_tight, rg_tight) - s_target) < 1e-10
    assert abs(_sat_entropy(tg_tight, rg_tight) - s_target) <= abs(
        _sat_entropy(tg_coarse, rg_coarse) - s_target
    )

    # 2. PI sequence converges Cauchy-wise as (_pm_tol, _sat_t_tol, _unsat_t_tol) -> 0
    out_default = pi(30.0, 1010.0, p, tc, r)
    out_mid = pi(
        30.0,
        1010.0,
        p,
        tc,
        r,
        _pm_tol=1e-5,
        _np_max=2000,
        _sat_t_tol=1e-8,
        _unsat_t_tol=1e-11,
    )
    out_tight = pi(
        30.0,
        1010.0,
        p,
        tc,
        r,
        _pm_tol=1e-9,
        _np_max=5000,
        _sat_t_tol=1e-11,
        _unsat_t_tol=1e-11,
    )
    out_ultra = pi(
        30.0,
        1010.0,
        p,
        tc,
        r,
        _pm_tol=1e-11,
        _np_max=5000,
        _sat_t_tol=1e-12,
        _unsat_t_tol=1e-12,
    )

    assert out_tight[2] == 1 and out_ultra[2] == 1
    assert abs(out_default[0] - out_tight[0]) < 0.05
    assert abs(out_mid[0] - out_tight[0]) < 1e-5
    assert abs(out_tight[0] - out_ultra[0]) < 1e-10
    assert abs(out_tight[1] - out_ultra[1]) < 1e-9

    # 3. cape() directly forwards _sat_t_tol and _unsat_t_tol
    t_k = tc + 273.15
    r_gg = r * 1e-3
    c_tight = cape(303.15, 0.020, 960.0, t_k, r_gg, p, _sat_t_tol=1e-11, _unsat_t_tol=1e-11)
    c_ultra = cape(303.15, 0.020, 960.0, t_k, r_gg, p, _sat_t_tol=1e-12, _unsat_t_tol=1e-12)
    assert c_tight[3] == 1 and c_ultra[3] == 1
    assert abs(c_tight[0] - c_ultra[0]) < 1e-9
