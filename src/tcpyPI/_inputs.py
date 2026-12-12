"""Physical inputs shared by the NumPy, xarray and plotting interfaces."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any, Literal, NamedTuple

import numpy as np

from .units import as_float_array, unwrap_pint_inputs

HumidityKind = Literal["mixing_ratio", "specific_humidity"]


class PIInputs(NamedTuple):
    """Five fields on a sounding grid. Keep the humidity convention until after validation."""

    sst: Any
    msl: Any
    p: Any
    t: Any
    humidity: Any
    humidity_kind: HumidityKind

    @classmethod
    def from_si(cls, arrays: Sequence[Any], kind: HumidityKind) -> PIInputs:
        """Materialize one SI batch, including masked arrays passed by Dask."""
        sst, msl, p, t, humidity = map(as_float_array, arrays)
        return cls(sst, msl, p, t, humidity, kind)

    def arrays(self) -> tuple[Any, ...]:
        """The two surface fields followed by the three profiles, in solver order."""
        return self.sst, self.msl, self.p, self.t, self.humidity

    def arguments(self) -> dict[str, Any]:
        """Keyword arguments for the PI calculation, including exactly one humidity field."""
        return {
            "sst": self.sst,
            "msl": self.msl,
            "p": self.p,
            "t": self.t,
            self.humidity_kind: self.humidity,
        }


def humidity_input(mixing_ratio: Any, specific_humidity: Any) -> tuple[HumidityKind, Any]:
    if (mixing_ratio is None) == (specific_humidity is None):
        raise ValueError("Provide exactly one of 'mixing_ratio' or 'specific_humidity'.")
    if mixing_ratio is not None:
        return "mixing_ratio", mixing_ratio
    return "specific_humidity", specific_humidity


def as_mixing_ratio(values: np.ndarray, kind: HumidityKind) -> np.ndarray:
    """Return r in kg/kg. Preserve missing q as NaN and flag out-of-range q with infinity."""
    if kind == "mixing_ratio":
        return values
    q = values
    valid = (q >= 0.0) & (q < 1.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(np.isnan(q), np.nan, np.where(valid, q / (1.0 - q), np.inf))


def pi_arrays(
    sst: Any, msl: Any, p: Any, t: Any, mixing_ratio: Any, specific_humidity: Any
) -> tuple[PIInputs, Any]:
    """Convert bare SI or consistently quantified inputs to float64, preserving masks."""
    kind, humidity = humidity_input(mixing_ratio, specific_humidity)
    magnitudes, registry = unwrap_pint_inputs(
        [
            ("sst", sst, "K"),
            ("msl", msl, "Pa"),
            ("p", p, "Pa"),
            ("t", t, "K"),
            (kind, humidity, "kg/kg"),
        ]
    )
    return PIInputs.from_si(magnitudes, kind), registry


def validate_missing_policy(subsurface_nans: str, missing_upper_humidity: str) -> None:
    """PI and standalone parcel ascent interpret missing levels the same way."""
    if subsurface_nans not in ("reject", "skip"):
        raise ValueError(f"subsurface_nans must be 'reject' or 'skip', got {subsurface_nans!r}.")
    if missing_upper_humidity not in ("reject", "zero"):
        raise ValueError(
            f"missing_upper_humidity must be 'reject' or 'zero', got {missing_upper_humidity!r}."
        )


def pressure_increases(p: np.ndarray) -> bool:
    """Validate a single non-missing pressure axis and report whether it starts aloft."""
    diffs = np.diff(p)
    if np.all(diffs > 0.0):
        return True
    if np.all(diffs < 0.0):
        return False
    raise ValueError(
        "1D pressure coordinate 'p' must be strictly monotonic (all decreasing or all increasing)."
    )
