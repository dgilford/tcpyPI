"""Pytest configuration: pre-warm Numba disk caches and gate opt-in live-download tests."""

from __future__ import annotations

from typing import Any

import numpy as np
import pytest


def pytest_addoption(parser: Any) -> None:
    """Register opt-in flag for live upstream download verification of the exotic corpus."""
    parser.addoption(
        "--run-download",
        action="store_true",
        default=False,
        help="Run @pytest.mark.download tests against live upstream ARCO-ERA5 and IGRA2 data.",
    )


def pytest_collection_modifyitems(config: Any, items: list[Any]) -> None:
    """Skip @pytest.mark.download tests by default unless --run-download is explicitly passed."""
    if config.getoption("--run-download"):
        return
    skip_download = pytest.mark.skip(
        reason="live upstream download test skipped by default (pass --run-download to execute)"
    )
    for item in items:
        if "download" in item.keywords:
            item.add_marker(skip_download)


def pytest_configure(config: Any) -> None:
    """Compile @njit(cache=True) kernels once on the controller to avoid xdist cache races."""
    if hasattr(config, "workerinput"):
        return

    from tcpyPI import potential_intensity

    p = np.array([100_000.0, 85_000.0, 50_000.0, 20_000.0, 5_000.0])
    t = np.array([300.0, 290.0, 265.0, 215.0, 205.0])
    r = np.array([0.018, 0.010, 0.002, 1e-4, 2e-6])
    # Warm both serial and parallel dispatchers + 1D/2D pressure paths once.
    potential_intensity(sst=302.0, msl=101_000.0, p=p, t=t, mixing_ratio=r, parallel=False)
    potential_intensity(
        sst=np.full(64, 302.0),
        msl=np.full(64, 101_000.0),
        p=p,
        t=np.broadcast_to(t, (64, 5)),
        mixing_ratio=np.broadcast_to(r, (64, 5)),
        parallel=True,
    )
