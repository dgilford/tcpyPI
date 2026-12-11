"""Deprecated mixed-unit v1 physical and empirical constants (for legacy shims only).

Note: ``ptop = 50.0`` here is in **hPa** (matching v1), whereas all v2 SI APIs use ``Pa``
(``p_top = 5000.0``) and :data:`tcpyPI.EMANUEL_THERMO` / :data:`tcpyPI.PHYSICAL_THERMO`.
"""

from __future__ import annotations

from ..constants import EMANUEL_THERMO

CPD: float = EMANUEL_THERMO.cpd
CPV: float = EMANUEL_THERMO.cpv
CL: float = EMANUEL_THERMO.cl
CPVMCL: float = EMANUEL_THERMO.cpvmcl
RV: float = EMANUEL_THERMO.rv
RD: float = EMANUEL_THERMO.rd
EPS: float = EMANUEL_THERMO.eps
ALV0: float = EMANUEL_THERMO.lv0
A: float = 1669.0
B: float = 122.0
b: float = 2.0
ptop: float = 50.0

__all__ = [
    "A",
    "ALV0",
    "B",
    "CL",
    "CPD",
    "CPV",
    "CPVMCL",
    "EPS",
    "RD",
    "RV",
    "b",
    "ptop",
]
