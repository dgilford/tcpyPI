"""Numba JIT compilation wrapper with pure-Python fallback for debugging and coverage.

Set ``TCPYPI_DISABLE_NUMBA=1`` before importing ``tcpyPI`` to execute all kernels
as plain Python functions. ``fastmath`` is strictly prohibited because missing-value
and status logic relies on IEEE 754 NaN semantics.
"""

from __future__ import annotations

import os
from collections.abc import Callable
from functools import wraps
from typing import Any, TypeVar

import numpy as np

F = TypeVar("F", bound=Callable[..., Any])


def _cast_python_scalars(value: Any) -> Any:
    if isinstance(value, np.floating):
        return float(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, tuple):
        if hasattr(value, "_fields"):
            return type(value)(*(_cast_python_scalars(v) for v in value))
        return tuple(_cast_python_scalars(v) for v in value)
    return value


def noop_njit(*args: Any, **kwargs: Any) -> Any:
    """Pure-Python decorator standing in for ``numba.njit`` when Numba is disabled."""
    if kwargs.get("fastmath"):
        raise ValueError("fastmath is prohibited in tcpyPI kernels.")

    def decorator(func: F) -> F:
        @wraps(func)
        def wrapper(*f_args: Any, **f_kwargs: Any) -> Any:
            return _cast_python_scalars(func(*f_args, **f_kwargs))

        return wrapper  # type: ignore[return-value]

    if len(args) == 1 and callable(args[0]) and not kwargs:
        return decorator(args[0])
    return decorator


NUMBA_DISABLED: bool = os.getenv("TCPYPI_DISABLE_NUMBA") == "1"
prange: Any

if NUMBA_DISABLED:
    njit = noop_njit
    prange = range
else:
    import numba as _nb

    def njit(*args: Any, **kwargs: Any) -> Any:
        """Compile with ``cache=True`` and ``nogil=True`` by default; forbid ``fastmath``."""
        if kwargs.get("fastmath"):
            raise ValueError("fastmath is prohibited in tcpyPI kernels.")
        if len(args) == 1 and callable(args[0]) and not kwargs:
            return _nb.njit(cache=True, nogil=True)(args[0])
        kwargs.setdefault("cache", True)
        if not kwargs.get("parallel", False):
            kwargs.setdefault("nogil", True)
        return _nb.njit(*args, **kwargs)

    prange = _nb.prange
