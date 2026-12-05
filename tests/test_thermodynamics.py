"""First-principles unit tests for SI moist thermodynamics and analytical derivatives."""

from __future__ import annotations

import math

import numpy as np
import pytest

from tcpyPI.constants import EMANUEL_THERMO, PHYSICAL_THERMO, make_thermo_constants
from tcpyPI.thermodynamics import (
    boiling_temperature,
    density_temperature,
    dewpoint_temperature,
    dln_es_dT,
    latent_heat,
    mixing_ratio,
    saturated_entropy_and_derivative,
    saturation_vapor_pressure,
    specific_humidity_to_mixing_ratio,
    total_entropy,
    unsaturated_entropy_and_derivative,
    vapor_pressure,
)


@pytest.mark.parametrize("thermo", [EMANUEL_THERMO, PHYSICAL_THERMO])
@pytest.mark.parametrize("T", [180.0, 220.0, 250.0, 273.15, 300.0, 325.0, 360.0])
def test_boiling_temperature_inverts_saturation_vapor_pressure(thermo, T):
    es = saturation_vapor_pressure(T, thermo)
    t_inv = boiling_temperature(es, thermo)
    assert math.isclose(t_inv, T, rel_tol=1e-14)
    assert math.isclose(dewpoint_temperature(es, thermo), T, rel_tol=1e-14)


@pytest.mark.parametrize("r", [0.0, 1e-6, 0.005, 0.018, 0.04])
@pytest.mark.parametrize("p", [100_000.0, 50_000.0, 10_000.0])
def test_vapor_pressure_and_mixing_ratio_round_trip(r, p):
    ev = vapor_pressure(r, p)
    assert 0.0 <= ev < p
    r_back = mixing_ratio(ev, p)
    assert math.isclose(r_back, r, rel_tol=1e-14, abs_tol=1e-16)


@pytest.mark.parametrize("q", [0.0, 1e-5, 0.015, 0.03])
def test_specific_humidity_to_mixing_ratio_identity(q):
    r = specific_humidity_to_mixing_ratio(q)
    assert math.isclose(q, r / (1.0 + r), rel_tol=1e-15, abs_tol=1e-16)


def test_dln_es_dT_matches_central_finite_difference():
    temps = np.linspace(180.0, 340.0, 80)
    h = 1e-4
    for T in temps:
        fd = (
            math.log(saturation_vapor_pressure(T + h)) - math.log(saturation_vapor_pressure(T - h))
        ) / (2.0 * h)
        assert math.isclose(dln_es_dT(T), fd, rel_tol=1e-9)


@pytest.mark.parametrize("thermo", [EMANUEL_THERMO, PHYSICAL_THERMO])
@pytest.mark.parametrize("p", [101_325.0, 70_000.0, 30_000.0, 7_000.0])
@pytest.mark.parametrize("r_total", [0.0, 0.005, 0.022])
def test_saturated_entropy_and_derivative_match_total_entropy_and_fd(thermo, p, r_total):
    t_boil = boiling_temperature(p, thermo)
    temps = np.linspace(180.0, t_boil - 2.0, 25)
    h = 1e-4
    for T in temps:
        s_sat, ds_dT, r_sat = saturated_entropy_and_derivative(T, p, r_total, thermo)
        # When r_total == r_sat, saturated_entropy_and_derivative equals total_entropy(T, r_sat, p).
        s_same_r, _, _ = saturated_entropy_and_derivative(T, p, r_sat, thermo)
        assert math.isclose(s_same_r, total_entropy(T, r_sat, p, thermo), rel_tol=1e-14)

        s_plus, _, _ = saturated_entropy_and_derivative(T + h, p, r_total, thermo)
        s_minus, _, _ = saturated_entropy_and_derivative(T - h, p, r_total, thermo)
        fd = (s_plus - s_minus) / (2.0 * h)
        assert math.isclose(ds_dT, fd, rel_tol=1e-8)


@pytest.mark.parametrize("thermo", [EMANUEL_THERMO, PHYSICAL_THERMO])
@pytest.mark.parametrize("p", [100_000.0, 85_000.0, 50_000.0])
@pytest.mark.parametrize("r_vapor", [1e-5, 0.008, 0.020])
def test_unsaturated_entropy_and_derivative_match_total_entropy_and_fd(thermo, p, r_vapor):
    ev = vapor_pressure(r_vapor, p, thermo)
    t_dew = dewpoint_temperature(ev, thermo)
    log_ev_ratio = math.log(ev / thermo.es0)
    p_dry = p - ev
    h = 1e-4

    for T in np.linspace(t_dew + 0.1, t_dew + 45.0, 20):
        s_val, ds_dT = unsaturated_entropy_and_derivative(T, p_dry, r_vapor, log_ev_ratio, thermo)
        assert math.isclose(s_val, total_entropy(T, r_vapor, p, thermo), rel_tol=1e-14)

        s_plus, _ = unsaturated_entropy_and_derivative(T + h, p_dry, r_vapor, log_ev_ratio, thermo)
        s_minus, _ = unsaturated_entropy_and_derivative(T - h, p_dry, r_vapor, log_ev_ratio, thermo)
        fd = (s_plus - s_minus) / (2.0 * h)
        assert math.isclose(ds_dT, fd, rel_tol=1e-8)


def test_total_entropy_is_continuous_in_dry_limit():
    T, p = 295.0, 95_000.0
    s_dry = total_entropy(T, 0.0, p)
    s_tiny = total_entropy(T, 1e-15, p)
    assert math.isfinite(s_dry)
    assert abs(s_tiny - s_dry) < 1e-10


def test_thermo_constants_derived_fields():
    custom = make_thermo_constants(cpd=1004.0, cpv=1850.0, cl=4186.0, rd=287.0, rv=461.5)
    assert math.isclose(custom.eps, 287.0 / 461.5, rel_tol=1e-15)
    assert math.isclose(custom.cpvmcl, 1850.0 - 4186.0, rel_tol=1e-15)
    assert latent_heat(293.15, custom) < latent_heat(273.15, custom)
    assert density_temperature(300.0, 0.02, 0.01, custom) < density_temperature(
        300.0, 0.01, 0.01, custom
    )
