"""Signed modularity replicate of MATLAB's ``modularity_signed.m``."""
from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike


def modularity_signed(adj: ArrayLike, communities: ArrayLike, gamma: float) -> float:
    adj_matrix = np.array(adj, dtype=float, copy=False)
    if adj_matrix.ndim != 2 or adj_matrix.shape[0] != adj_matrix.shape[1]:
        raise ValueError("adjacency must be a square matrix")

    com = np.array(communities, dtype=int, copy=False).reshape(-1)
    if com.size != adj_matrix.shape[0]:
        raise ValueError("community vector must match adjacency size")

    apos = np.where(adj_matrix > 0, adj_matrix, 0.0)
    aneg = np.where(adj_matrix < 0, -adj_matrix, 0.0)

    kp = apos.sum(axis=0)
    mp = kp.sum()
    bp = apos - gamma
    mask = np.equal.outer(com, com).astype(float)
    qp = float((mask * bp).sum() / mp) if mp else 0.0

    kn = aneg.sum(axis=0)
    mn = kn.sum() + mp
    bn = aneg - gamma
    qn = float((mask * bn).sum() / mn) if mn else 0.0

    return qp - qn
