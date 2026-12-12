"""Mutually exclusive column status codes and CF-1.8 flag metadata for tcpyPI v2."""

from __future__ import annotations

from enum import IntEnum
from typing import Any

import numpy as np


class ParcelStatus(IntEnum):
    """Outcome of a single parcel ascent (:func:`tcpyPI.lift_parcel`)."""

    OK = 0
    NO_BUOYANCY = 1
    TOP_TRUNCATED = 2
    MISSING_DATA = 20
    UNPHYSICAL_INPUT = 24
    SOLVER_NONCONVERGENCE = 32


class SolverTier(IntEnum):
    """Highest equilibrium search stage reached, independent of the physical status.

    NOT_RUN means the input was rejected before solving. ORDINARY covers prediction and
    the first uniqueness check. REFINED uses a tighter bound or retries that check.
    GLOBAL searches for other equilibria. EXCEPTIONAL handles an outflow switch or
    decides a pressure cell at the solver's resolution limit.
    """

    NOT_RUN = -1
    ORDINARY = 0
    REFINED = 1
    GLOBAL = 2
    EXCEPTIONAL = 3


class PotentialIntensityStatus(IntEnum):
    """Mutually exclusive per-column outcome of a potential intensity calculation.

    Codes are grouped by decade:
    - ``0..9``: Valid physical equilibrium; ``vmax`` and ``pmin`` are guaranteed finite.
    - ``10..19``: Expected geophysical masks (land / cold SST); all float outputs are ``NaN``.
    - ``20..29``: Missing or unphysical column data; all float outputs are ``NaN``.
    - ``30..39``: Supercriticality or numerical non-convergence; all float outputs are ``NaN``.
    """

    OK = 0
    ZERO_NO_BUOYANCY = 1
    ZERO_SUBCRITICAL = 2
    OK_TOP_TRUNCATED = 3
    OK_OUTFLOW_AMBIGUOUS = 4
    OK_MULTIPLE_EQUILIBRIA = 5

    MISSING_SST = 10
    COLD_SST = 11

    MISSING_PRESSURE = 20
    MISSING_TEMPERATURE = 21
    MISSING_SURFACE_HUMIDITY = 22
    MISSING_HUMIDITY = 23
    UNPHYSICAL_INPUT = 24

    HYPERCANE_NO_EQUILIBRIUM = 30
    SOLVER_NONCONVERGENCE = 32

    @property
    def is_ok(self) -> bool:
        """Return ``True`` when ``vmax`` and ``pmin`` represent a valid equilibrium."""
        return int(self) < 10


VALID_STATUS_MAX: int = 9

# Plain integer constants for zero-overhead use inside Numba @njit kernels.
TIER_NOT_RUN = int(SolverTier.NOT_RUN)
TIER_ORDINARY = int(SolverTier.ORDINARY)
TIER_REFINED = int(SolverTier.REFINED)
TIER_GLOBAL = int(SolverTier.GLOBAL)
TIER_EXCEPTIONAL = int(SolverTier.EXCEPTIONAL)

PARCEL_OK: int = int(ParcelStatus.OK)
PARCEL_NO_BUOYANCY: int = int(ParcelStatus.NO_BUOYANCY)
PARCEL_TOP_TRUNCATED: int = int(ParcelStatus.TOP_TRUNCATED)
PARCEL_MISSING_DATA: int = int(ParcelStatus.MISSING_DATA)
PARCEL_UNPHYSICAL_INPUT: int = int(ParcelStatus.UNPHYSICAL_INPUT)
PARCEL_SOLVER_NONCONVERGENCE: int = int(ParcelStatus.SOLVER_NONCONVERGENCE)
PARCEL_FAILURE_MIN: int = int(ParcelStatus.MISSING_DATA)

STATUS_OK: int = int(PotentialIntensityStatus.OK)
STATUS_ZERO_NO_BUOYANCY: int = int(PotentialIntensityStatus.ZERO_NO_BUOYANCY)
STATUS_ZERO_SUBCRITICAL: int = int(PotentialIntensityStatus.ZERO_SUBCRITICAL)
STATUS_OK_TOP_TRUNCATED: int = int(PotentialIntensityStatus.OK_TOP_TRUNCATED)
STATUS_OK_OUTFLOW_AMBIGUOUS: int = int(PotentialIntensityStatus.OK_OUTFLOW_AMBIGUOUS)
STATUS_OK_MULTIPLE_EQUILIBRIA: int = int(PotentialIntensityStatus.OK_MULTIPLE_EQUILIBRIA)
STATUS_MISSING_SST: int = int(PotentialIntensityStatus.MISSING_SST)
STATUS_COLD_SST: int = int(PotentialIntensityStatus.COLD_SST)
STATUS_MISSING_PRESSURE: int = int(PotentialIntensityStatus.MISSING_PRESSURE)
STATUS_MISSING_TEMPERATURE: int = int(PotentialIntensityStatus.MISSING_TEMPERATURE)
STATUS_MISSING_SURFACE_HUMIDITY: int = int(PotentialIntensityStatus.MISSING_SURFACE_HUMIDITY)
STATUS_MISSING_HUMIDITY: int = int(PotentialIntensityStatus.MISSING_HUMIDITY)
STATUS_UNPHYSICAL_INPUT: int = int(PotentialIntensityStatus.UNPHYSICAL_INPUT)
STATUS_HYPERCANE_NO_EQUILIBRIUM: int = int(PotentialIntensityStatus.HYPERCANE_NO_EQUILIBRIUM)
STATUS_SOLVER_NONCONVERGENCE: int = int(PotentialIntensityStatus.SOLVER_NONCONVERGENCE)


def cf_status_attrs() -> dict[str, Any]:
    """Return CF-1.8 ``flag_values`` and ``flag_meanings`` attributes for status outputs."""
    members = list(PotentialIntensityStatus)
    return {
        "standard_name": "status_flag",
        "long_name": "Potential intensity calculation status",
        "flag_values": np.array([int(m) for m in members], dtype=np.uint8),
        "flag_meanings": " ".join(m.name.lower() for m in members),
    }


def summarize_status_counts(
    status: np.ndarray | int | PotentialIntensityStatus,
) -> dict[str, int]:
    """Count occurrences of each :class:`PotentialIntensityStatus` name in ``status``."""
    arr = np.asarray(status, dtype=np.uint8)
    values, counts = np.unique(arr, return_counts=True)
    by_code = {int(m): m.name for m in PotentialIntensityStatus}
    return {
        by_code.get(int(v), f"UNKNOWN_{int(v)}"): int(c)
        for v, c in zip(values, counts, strict=True)
    }


def map_status_to_legacy_ifl(status: int | np.ndarray) -> int | np.ndarray:
    """Map v2 :class:`PotentialIntensityStatus` codes onto legacy v1 ``IFL`` ``{0, 1, 2, 3}``."""
    if isinstance(status, (int, np.integer, PotentialIntensityStatus)):
        code = int(status)
        if code < 10:
            return 1
        if code in (10, 11, 24):
            return 0
        if code in (20, 21, 22, 23):
            return 3
        return 2

    arr = np.asarray(status, dtype=np.uint8)
    ifl = np.full(arr.shape, 2, dtype=np.int64)
    ifl[arr < 10] = 1
    ifl[(arr == 10) | (arr == 11) | (arr == 24)] = 0
    ifl[(arr >= 20) & (arr <= 23)] = 3
    return ifl
