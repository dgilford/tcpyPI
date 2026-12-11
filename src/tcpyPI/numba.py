"""Backward-compatible alias for :mod:`tcpyPI._numba`."""

from ._numba import NUMBA_DISABLED, njit, noop_njit, prange

__all__ = ["NUMBA_DISABLED", "njit", "noop_njit", "prange"]
