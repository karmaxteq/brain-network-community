"""Lite MRCC replication (``get_FCmodules_MRCClite``)."""
from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike

from .community_louvain2 import community_louvain2
from .agreement import agreement
from .consensus import consensus_und


def get_fcmodules_mrcclite(
    k: ArrayLike,
    sam1: int,
    sam2: int,
    max_c: int,
    r1: float,
    r2: float,
) -> tuple[np.ndarray, np.ndarray, float, np.ndarray, np.ndarray]:
    matrix = np.array(k, dtype=float, copy=False)
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
        raise ValueError("Input matrix must be square")

    n = matrix.shape[0]
    gam_range = np.linspace(r1, r2, sam1)
    ciall = np.zeros((n, gam_range.size), dtype=int)
    for idx, gamma in enumerate(gam_range):
        ci, _ = community_louvain2(matrix, gamma=gamma, b="potts")
        ciall[:, idx] = ci

    counts = ciall.max(axis=0)
    valid = np.where((counts > 1) & (counts < max_c))[0]
    if valid.size == 0:
        raise ValueError("No valid gamma range found for given constraints")
    g1 = gam_range[valid[0]]
    g2 = gam_range[valid[-1]]

    gam_range = np.linspace(g1, g2, sam2)
    ciall = np.zeros((n, gam_range.size), dtype=int)
    for idx, gamma in enumerate(gam_range):
        ci, _ = community_louvain2(matrix, gamma=gamma, b="potts")
        ciall[:, idx] = ci

    counts = ciall.max(axis=0)
    use = np.where((counts > 1) & (counts < max_c))[0]
    ciall = ciall[:, use]

    aall = agreement(ciall) / max(len(use), 1)
    anull = 0.0
    for col in range(ciall.shape[1]):
        hist = np.bincount(ciall[:, col], minlength=n + 1)[1:]
        probs = hist / n
        anull += np.sum(probs * (np.maximum(hist - 1, 0) / (n - 1)))
    a = aall - anull / max(len(use), 1)
    tau = 0.0
    ciu = consensus_und(a, tau, reps=10)

    return ciu, aall, anull, a, ciall
