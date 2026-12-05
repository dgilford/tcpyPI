"""Mutually exclusive column status codes and CF-1.8 flag metadata for tcpyPI v2."""

from __future__ import annotations

from enum import IntEnum
from typing import Any

import numpy as np


class CAPEStatus(IntEnum):
    """Outcome of a single parcel CAPE ascent."""

    OK = 0
    NO_BUOYANCY = 1
    TOP_TRUNCATED = 2
    MISSING_DATA = 20
    UNPHYSICAL_INPUT = 24
    SOLVER_NONCONVERGENCE = 32


class PIStatus(IntEnum):
    """Mutually exclusive per-column outcome of a potential intensity calculation.

    Codes are grouped by decade:
    - ``0..9``: Valid physical equilibrium; ``vmax`` and ``pmin`` are guaranteed finite.
    - ``10..19``: Expected geophysical masks (land / cold SST); all float outputs are ``NaN``.
    - ``20..29``: Missing or unphysical column data; all float outputs are ``NaN``.
    - ``30..39``: Supercriticality or numerical non-convergence; all float outputs are ``NaN``.
    """

    OK = 0
    ZERO_PI_NO_BUOYANCY = 1
    ZERO_PI_SUBCRITICAL = 2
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
CAPE_OK: int = int(CAPEStatus.OK)
CAPE_NO_BUOYANCY: int = int(CAPEStatus.NO_BUOYANCY)
CAPE_TOP_TRUNCATED: int = int(CAPEStatus.TOP_TRUNCATED)
CAPE_MISSING_DATA: int = int(CAPEStatus.MISSING_DATA)
CAPE_UNPHYSICAL_INPUT: int = int(CAPEStatus.UNPHYSICAL_INPUT)
CAPE_SOLVER_NONCONVERGENCE: int = int(CAPEStatus.SOLVER_NONCONVERGENCE)
CAPE_FAILURE_MIN: int = int(CAPEStatus.MISSING_DATA)

PI_OK: int = int(PIStatus.OK)
PI_ZERO_NO_BUOYANCY: int = int(PIStatus.ZERO_PI_NO_BUOYANCY)
PI_ZERO_SUBCRITICAL: int = int(PIStatus.ZERO_PI_SUBCRITICAL)
PI_OK_TOP_TRUNCATED: int = int(PIStatus.OK_TOP_TRUNCATED)
PI_OK_OUTFLOW_AMBIGUOUS: int = int(PIStatus.OK_OUTFLOW_AMBIGUOUS)
PI_OK_MULTIPLE_EQUILIBRIA: int = int(PIStatus.OK_MULTIPLE_EQUILIBRIA)
PI_MISSING_SST: int = int(PIStatus.MISSING_SST)
PI_COLD_SST: int = int(PIStatus.COLD_SST)
PI_MISSING_PRESSURE: int = int(PIStatus.MISSING_PRESSURE)
PI_MISSING_TEMPERATURE: int = int(PIStatus.MISSING_TEMPERATURE)
PI_MISSING_SURFACE_HUMIDITY: int = int(PIStatus.MISSING_SURFACE_HUMIDITY)
PI_MISSING_HUMIDITY: int = int(PIStatus.MISSING_HUMIDITY)
PI_UNPHYSICAL_INPUT: int = int(PIStatus.UNPHYSICAL_INPUT)
PI_HYPERCANE_NO_EQUILIBRIUM: int = int(PIStatus.HYPERCANE_NO_EQUILIBRIUM)
PI_SOLVER_NONCONVERGENCE: int = int(PIStatus.SOLVER_NONCONVERGENCE)


def cf_status_attrs() -> dict[str, Any]:
    """Return CF-1.8 ``flag_values`` and ``flag_meanings`` attributes for ``PIStatus``."""
    members = list(PIStatus)
    return {
        "standard_name": "status_flag",
        "long_name": "Potential intensity calculation status",
        "flag_values": np.array([int(m) for m in members], dtype=np.uint8),
        "flag_meanings": " ".join(m.name.lower() for m in members),
    }


def summarize_status_counts(status: np.ndarray | int | PIStatus) -> dict[str, int]:
    """Count occurrences of each :class:`PIStatus` name in ``status``."""
    arr = np.asarray(status, dtype=np.uint8)
    values, counts = np.unique(arr, return_counts=True)
    by_code = {int(m): m.name for m in PIStatus}
    return {
        by_code.get(int(v), f"UNKNOWN_{int(v)}"): int(c)
        for v, c in zip(values, counts, strict=True)
    }


def map_status_to_legacy_ifl(status: int | np.ndarray) -> int | np.ndarray:
    """Map v2 :class:`PIStatus` codes onto legacy v1 ``IFL`` integers ``{0, 1, 2, 3}``."""
    if isinstance(status, (int, np.integer, PIStatus)):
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
