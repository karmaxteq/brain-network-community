"""Consensus clustering wrappers."""
from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike

import bct


def consensus_und(
    matrix: ArrayLike,
    tau: float,
    reps: int,
    seed: int | None = None,
) -> np.ndarray:
    mat = np.array(matrix, dtype=float, copy=False)
    if mat.ndim != 2 or mat.shape[0] != mat.shape[1]:
        raise ValueError("matrix must be square")
    ci = bct.consensus_und(mat, tau, reps=reps, seed=seed)
    return np.array(ci, dtype=int)
