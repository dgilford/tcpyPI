"""tcpyPI: Tropical cyclone potential intensity calculations in Python (Bister & Emanuel 2002)."""

from __future__ import annotations

import importlib
import warnings
from importlib.metadata import PackageNotFoundError, version
from typing import TYPE_CHECKING, Any

from . import (
    constants,
    diagnostics,
    parcel,
    solvers,
    status,
    thermodynamics,
)
from ._potential_intensity import PIDiagnostics, PIOptions, PIResult, potential_intensity
from .constants import EMANUEL_THERMO, PHYSICAL_THERMO, ThermoConstants, make_thermo_constants
from .diagnostics import LogDecomposition, decompose_pi_log, disequilibrium, efficiency
from .parcel import CAPEResult, lift_parcel
from .status import CAPEStatus, PIStatus, cf_status_attrs, summarize_status_counts

if TYPE_CHECKING:
    from . import legacy as legacy
    from . import xarray as xarray

try:
    __version__ = version("tcpyPI")
except PackageNotFoundError:  # pragma: no cover
    __version__ = "0.0.0+unknown"

__all__ = [
    "CAPEResult",
    "CAPEStatus",
    "EMANUEL_THERMO",
    "LogDecomposition",
    "PHYSICAL_THERMO",
    "PIDiagnostics",
    "PIOptions",
    "PIResult",
    "PIStatus",
    "ThermoConstants",
    "__version__",
    "cf_status_attrs",
    "constants",
    "decompose_pi_log",
    "diagnostics",
    "disequilibrium",
    "efficiency",
    "lift_parcel",
    "make_thermo_constants",
    "parcel",
    "potential_intensity",
    "solvers",
    "status",
    "summarize_status_counts",
    "thermodynamics",
    "xarray",
]

_REMOVED_V1_SYMBOLS: dict[str, tuple[str, str]] = {
    "pi": ("tcpyPI.potential_intensity", "from tcpyPI.legacy import pi"),
    "cape": ("tcpyPI.lift_parcel", "from tcpyPI.legacy import cape"),
    "solve_temperature_from_entropy": (
        "tcpyPI.solvers.solve_saturated_temperature",
        "from tcpyPI.legacy import solve_temperature_from_entropy",
    ),
    "log_decompose_pi": (
        "tcpyPI.decompose_pi_log",
        "from tcpyPI.legacy import log_decompose_pi",
    ),
    "pi_log_decomposition": (
        "tcpyPI.potential_intensity(..., diagnostics=True)",
        "from tcpyPI.legacy import pi_log_decomposition",
    ),
}


class _RemovedV1Callable:
    """Migration stub returned on root ``tcpyPI.<v1_func>`` lookups."""

    __slots__ = ("_legacy_import", "_name", "_v2_alternative")

    def __init__(self, name: str, v2_alternative: str, legacy_import: str) -> None:
        self._name = name
        self._v2_alternative = v2_alternative
        self._legacy_import = legacy_import

    def __call__(self, *args: Any, **kwargs: Any) -> Any:
        raise TypeError(
            f"tcpyPI.{self._name}() was removed from the root tcpyPI namespace in v2.0. "
            f"For the v2 SI API, use {self._v2_alternative}; "
            f"for the deprecated v1 mixed-unit API, import '{self._legacy_import}' explicitly."
        )

    def __repr__(self) -> str:
        return f"<removed v1 symbol tcpyPI.{self._name}; use '{self._legacy_import}'>"


def __getattr__(name: str) -> Any:
    if name == "xarray":
        return importlib.import_module(".xarray", __name__)
    if name == "legacy":
        return importlib.import_module(".legacy", __name__)
    if name in ("analyses", "utilities"):
        return importlib.import_module(f".{name}", __name__)
    if name in _REMOVED_V1_SYMBOLS:
        v2_alt, legacy_imp = _REMOVED_V1_SYMBOLS[name]
        warnings.warn(
            f"tcpyPI.{name} was moved out of the root tcpyPI namespace in v2.0; "
            f"use {v2_alt} (SI units) or '{legacy_imp}' (deprecated v1 mixed units).",
            DeprecationWarning,
            stacklevel=2,
        )
        return _RemovedV1Callable(name, v2_alt, legacy_imp)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
