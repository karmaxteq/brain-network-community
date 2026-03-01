"""Compute O-information using log-determinant formulation."""
from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike

from .logdet import logdet

# Constant 2*pi*e used in entropy terms.
PIE1 = 2.0 * np.pi * np.e


def calc_o_logdet(cov: ArrayLike) -> tuple[float, float, float]:
    """Compute O-information, integration, and dual total measures."""
    mat = np.array(cov, dtype=float, copy=False)
    if mat.ndim != 2 or mat.shape[0] != mat.shape[1]:
        raise ValueError("covariance must be a square 2-D array")

    n = mat.shape[0]
    
    # Entropy of the full covariance.
    h_n = 0.5 * (logdet(mat, method="chol") + n * np.log(PIE1))
    
    # Sum of marginal entropies.
    h_xi = 0.5 * np.log(PIE1 * np.diag(mat)).sum()

    # Leave-one-out entropies.
    h_n1 = 0.0
    for idx in range(n):
        mask = np.ones(n, dtype=bool)
        mask[idx] = False
        sub = mat[mask][:, mask]
        h_n1 += 0.5 * (logdet(sub, method="chol") + (n - 1) * np.log(PIE1))

    # O-information and related quantities.
    o_info = (n - 2) * h_n + h_xi - h_n1
    integration = h_xi - h_n
    dual_total = integration - o_info
    
    return float(o_info), float(integration), float(dual_total)
