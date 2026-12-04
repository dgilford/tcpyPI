"""Tests for reversible-entropy conservation along unsaturated parcel ascents in ``cape()``."""

import numpy as np
import pytest
from test_cape_first_layer import _saturated_parcel
from test_cape_jmin import _profile_si

from tcpyPI import constants, utilities
from tcpyPI.pi import cape


@pytest.mark.parametrize(
    "TP, RP, PP, P_upper",
    [
        (301.15, 0.014, 1000.0, 960.0),
        (305.0, 0.018, 1010.0, 950.0),
        (295.0, 0.005, 950.0, 800.0),
        (290.0, 1e-4, 900.0, 500.0),
    ],
)
def test_unsaturated_ascent_conserves_reversible_entropy(TP, RP, PP, P_upper):
    # On a 3-level column ending at P_upper (with ptop = P_upper), a buoyant
    # parcel's CAPE over a single layer [P_upper, PP] equals
    # 0.5 * RD * ln(PP / P_upper) * (b_lower + b_upper), from which cape()'s
    # lifted parcel temperature TG at P_upper can be recovered directly.
    P = np.array([PP, 0.5 * (PP + P_upper), P_upper])
    T = np.full(3, 220.0)
    R = np.zeros(3)

    # Compare a two-layer and trimmed one-layer ascent by launching directly at P[1].
    S = utilities.entropy_S(TP, RP, P[1])
    caped, tob, lnb, flag = cape(TP, RP, P[1], T, R, P, ptop=P_upper)
    assert flag == 1 and lnb == P_upper and tob == 220.0

    b_lower = utilities.Trho(TP, RP, RP) - 220.0
    depth = np.log(P[1] / P_upper)
    b_upper = 2.0 * caped / (constants.RD * depth) - b_lower
    tlvr_upper = b_upper + 220.0
    tg_upper = tlvr_upper * (1.0 + RP) / (1.0 + RP / constants.EPS)

    np.testing.assert_allclose(utilities.entropy_S(tg_upper, RP, P_upper), S, rtol=1e-13)


@pytest.mark.parametrize("p_target", [950.0, 925.0, 900.0])
def test_cape_is_continuous_as_saturation_level_crosses_grid_levels(p_target):
    # Find the mixing ratio rp_sat where a parcel lifted from PP = 1000 hPa
    # reaches exact saturation (S == S_SAT) right on sounding level p_target,
    # then step across rp_sat so p_target switches between the unsaturated and
    # saturated branches.
    _, _, P, T, R = _profile_si()
    TP = T[0] + 2.0
    PP = 1000.0

    lo, hi = 0.010, 0.024
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        s = utilities.entropy_S(TP, mid, PP)
        ev_j = utilities.ev(mid, p_target)
        log_e = np.log(ev_j / 6.112)
        tsat = utilities.T_Ctok(243.5 * log_e / (17.67 - log_e))
        s_sat = utilities.entropy_S(tsat, mid, p_target)
        if s >= s_sat:
            lo = mid
        else:
            hi = mid
    rp_sat = 0.5 * (lo + hi)

    at = cape(TP, rp_sat, PP, T, R, P)
    assert at[3] == 1 and at[0] > 0.0
    for eps in (1e-6, 1e-8, 1e-10):
        unsat_side = cape(TP, rp_sat - eps, PP, T, R, P)
        sat_side = cape(TP, rp_sat + eps, PP, T, R, P)
        assert unsat_side[3] == sat_side[3] == 1
        # Bounded only by the 0.001 K Newton stopping tolerance on the saturated side.
        assert abs(sat_side[0] - unsat_side[0]) < 2.0e6 * eps + 0.02


@pytest.mark.parametrize("ascent_flag", [0, 1])
@pytest.mark.parametrize("sounding", ["example", "arabian_sea", "black_sea"])
def test_saturated_parcel_is_unaffected_by_unsaturated_branch(ascent_flag, sounding):
    # A parcel launched at RH = 1 has S == S_SAT(PP) < S_SAT(P[j]) at every
    # P[j] < PP, so reversible and pseudo-adiabatic saturated ascents never
    # enter the unsaturated solver above launch.
    TP, RP, PP, T, R, P = _saturated_parcel(sounding, 962.5)
    caped, tob, lnb, flag = cape(TP, RP, PP, T, R, P, ascent_flag=ascent_flag)
    assert flag == 1
    assert caped > 0.0 and np.isfinite(tob) and np.isfinite(lnb)
