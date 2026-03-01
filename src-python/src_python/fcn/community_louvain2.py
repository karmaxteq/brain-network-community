"""Wrapper around ``bct.community_louvain`` mirroring MATLAB usage."""
from __future__ import annotations

from typing import Any

import numpy as np

import bct


def community_louvain2(
    w: np.ndarray,
    gamma: float | None = 1.0,
    m0: np.ndarray | None = None,
    b: str | np.ndarray | None = "modularity",
    *,
    seed: int | None = None,
) -> tuple[np.ndarray, float]:
    matrix = np.array(w, dtype=float, copy=False)
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
        raise ValueError("Input matrix must be square")

    kwargs: dict[str, Any] = {}
    if gamma is not None:
        kwargs["gamma"] = gamma
    if m0 is not None:
        kwargs["ci"] = np.array(m0, dtype=int)
    if b is not None:
        kwargs["B"] = b
    if seed is not None:
        kwargs["seed"] = seed

    ci, q = bct.community_louvain(matrix, **kwargs)
    return np.array(ci, dtype=int), float(q)
