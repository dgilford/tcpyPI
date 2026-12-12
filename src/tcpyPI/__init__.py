"""tcpyPI: Tropical cyclone potential intensity calculations in Python (Bister & Emanuel 2002)."""

from __future__ import annotations

import importlib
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
from ._potential_intensity import (
    PotentialIntensityDiagnostics,
    PotentialIntensityOptions,
    PotentialIntensityResult,
    potential_intensity,
)
from .constants import EMANUEL_THERMO, PHYSICAL_THERMO, ThermoConstants, make_thermo_constants
from .diagnostics import LogDecomposition, disequilibrium, efficiency, log_decomposition
from .parcel import ParcelResult, lift_parcel
from .status import (
    ParcelStatus,
    PotentialIntensityStatus,
    SolverTier,
    cf_status_attrs,
    summarize_status_counts,
)

if TYPE_CHECKING:
    from . import legacy as legacy
    from . import plotting as plotting
    from . import xarray as xarray

try:
    __version__ = version("tcpyPI")
except PackageNotFoundError:  # pragma: no cover
    __version__ = "0.0.0+unknown"

__all__ = [
    "EMANUEL_THERMO",
    "LogDecomposition",
    "PHYSICAL_THERMO",
    "ParcelResult",
    "ParcelStatus",
    "PotentialIntensityDiagnostics",
    "PotentialIntensityOptions",
    "PotentialIntensityResult",
    "PotentialIntensityStatus",
    "SolverTier",
    "ThermoConstants",
    "__version__",
    "cf_status_attrs",
    "constants",
    "diagnostics",
    "disequilibrium",
    "efficiency",
    "lift_parcel",
    "log_decomposition",
    "make_thermo_constants",
    "parcel",
    "plotting",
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
        "tcpyPI.log_decomposition",
        "from tcpyPI.legacy import log_decompose_pi",
    ),
    "pi_log_decomposition": (
        "tcpyPI.potential_intensity(..., diagnostics=True)",
        "from tcpyPI.legacy import pi_log_decomposition",
    ),
}

_MOVED_V1_CONSTANTS = frozenset(
    {"A", "ALV0", "B", "CL", "CPD", "CPV", "CPVMCL", "EPS", "RD", "RV", "b", "ptop"}
)

_MOVED_V1_UTILITIES = frozenset(
    {
        "Lv",
        "T_Ctok",
        "T_ktoC",
        "Trho",
        "convert_lon_to180",
        "convert_lon_to360",
        "decompose_pi",
        "e_pLCL",
        "entropy_S",
        "es_cc",
        "ev",
        "pi_diseq_resid",
        "pi_efficiency",
        "rv",
    }
)


def __getattr__(name: str) -> Any:
    if name == "xarray":
        return importlib.import_module(".xarray", __name__)
    if name == "plotting":
        return importlib.import_module(".plotting", __name__)
    if name == "legacy":
        return importlib.import_module(".legacy", __name__)
    if name in ("analyses", "utilities"):
        return importlib.import_module(f".{name}", __name__)
    if name in _REMOVED_V1_SYMBOLS:
        v2_alt, legacy_imp = _REMOVED_V1_SYMBOLS[name]
        raise AttributeError(
            f"module {__name__!r} has no attribute {name!r}: tcpyPI.{name} was moved out of "
            f"the root tcpyPI namespace in v2.0. For the v2 SI API, use {v2_alt}; "
            f"for the deprecated v1 mixed-unit API, import '{legacy_imp}' explicitly."
        )
    if name in _MOVED_V1_CONSTANTS:
        raise AttributeError(
            f"module {__name__!r} has no attribute {name!r}: v1 constant {name!r} moved out of "
            f"the root namespace in v2.0; use EMANUEL_THERMO / PHYSICAL_THERMO or "
            f"'from tcpyPI.legacy.constants import {name}'."
        )
    if name in _MOVED_V1_UTILITIES:
        raise AttributeError(
            f"module {__name__!r} has no attribute {name!r}: v1 helper {name!r} moved out of "
            f"the root namespace in v2.0; use tcpyPI.thermodynamics / tcpyPI.diagnostics or "
            f"'from tcpyPI.utilities import {name}'."
        )
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
