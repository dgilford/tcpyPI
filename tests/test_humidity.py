import numpy as np
import pytest

import tcpyPI
from tcpyPI.utilities import specific_humidity_to_mixing_ratio


def test_exported_at_top_level():
    assert tcpyPI.specific_humidity_to_mixing_ratio is specific_humidity_to_mixing_ratio


def test_formula_kgkg():
    q = np.array([0.0, 0.005, 0.018, 0.025])
    np.testing.assert_allclose(
        specific_humidity_to_mixing_ratio(q, units="kg/kg"), q / (1 - q), rtol=1e-15
    )


def test_gkg_matches_kgkg_and_round_trips():
    q_gkg = np.array([0.1, 5.0, 18.0, 25.0])
    r_gkg = specific_humidity_to_mixing_ratio(q_gkg)
    np.testing.assert_allclose(
        r_gkg, 1000 * specific_humidity_to_mixing_ratio(q_gkg / 1000, units="kg/kg"), rtol=1e-14
    )
    # Inverse: q = r / (1 + r)
    np.testing.assert_allclose(1000 * (r_gkg / 1000) / (1 + r_gkg / 1000), q_gkg, rtol=1e-14)
    assert np.all(r_gkg > q_gkg)


def test_scalar_and_nan():
    assert isinstance(specific_humidity_to_mixing_ratio(18.0), float)
    out = specific_humidity_to_mixing_ratio(np.array([np.nan, 10.0]))
    assert np.isnan(out[0]) and np.isfinite(out[1])


def test_bad_units():
    with pytest.raises(ValueError):
        specific_humidity_to_mixing_ratio(18.0, units="g/g")
