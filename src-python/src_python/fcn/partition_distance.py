"""Partition distance helpers built on top of ``bct.partition_distance``."""
from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike

import bct


def _dist(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    vi, mi = bct.partition_distance(x.astype(int), y.astype(int))
    return float(vi), float(mi)


def partition_distance(partitions: ArrayLike, reference: ArrayLike | None = None) -> tuple[np.ndarray, np.ndarray]:
    arr = np.array(partitions, dtype=int)
    if arr.ndim == 1:
        if reference is None:
            raise ValueError("Reference partition required for 1-D input")
        vi, mi = _dist(arr, np.array(reference, dtype=int).reshape(-1))
        return np.array([vi]), np.array([mi])

    if arr.ndim != 2:
        raise ValueError("partitions must be 1-D or 2-D")

    n_nodes, n_part = arr.shape
    if reference is None:
        vi = np.zeros((n_part, n_part), dtype=float)
        mi = np.zeros((n_part, n_part), dtype=float)
        for i in range(n_part):
            for j in range(n_part):
                vi[i, j], mi[i, j] = _dist(arr[:, i], arr[:, j])
        return vi, mi

    ref = np.array(reference, dtype=int).reshape(-1)
    if ref.size != n_nodes:
        raise ValueError("Reference partition size mismatch")

    vi = np.zeros(n_part, dtype=float)
    mi = np.zeros(n_part, dtype=float)
    for i in range(n_part):
        vi[i], mi[i] = _dist(arr[:, i], ref)
    return vi, mi
