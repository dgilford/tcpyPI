"""Outflow interpolation on a log-pressure grid."""

import numpy as np
import pytest
from test_cape_first_layer import _boundary_layer_parcel, _saturated_parcel

from tcpyPI.pi import cape


@pytest.mark.parametrize("sounding", ["example", "black_sea"])
@pytest.mark.parametrize("parcel", [_boundary_layer_parcel, _saturated_parcel])
@pytest.mark.parametrize("PP", [1000.0, 987.5, 950.0])
def test_outflow_pressure_and_temperature_share_a_log_pressure_weight(sounding, parcel, PP):
    TP, RP, PP, T, R, P = parcel(sounding, PP)
    _, tob, lnb, flag = cape(TP, RP, PP, T, R, P)
    assert flag == 1
    expected = np.interp(np.log(lnb), np.log(P[::-1]), T[::-1])
    np.testing.assert_allclose(tob, expected, rtol=1e-13)
