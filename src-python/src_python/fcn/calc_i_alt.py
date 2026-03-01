"""Compute I_alt from a covariance matrix."""
from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike


# Constant 2*pi*e used in entropy terms.
PIE1 = 2.0 * np.pi * np.e


def calc_i_alt(cov: ArrayLike) -> float:
    """Compute the I_alt information measure for a covariance matrix."""
    mat = np.array(cov, dtype=float, copy=False)
    if mat.ndim != 2 or mat.shape[0] != mat.shape[1]:
        raise ValueError("covariance must be a square 2-D array")

    # Use Cholesky to compute log-determinant.
    cholesky = np.linalg.cholesky(mat)
    d_term = 2.0 * np.log(np.diag(cholesky)).sum()  # log|Σ|
    
    # Diagonal variance terms.
    diag = np.diag(mat)
    if np.any(diag <= 0):
        raise ValueError("Covariance matrix has non-positive diagonal entries")

    n = mat.shape[0]
    
    # Differential entropy terms for multivariate Gaussian.
    return float(0.5 * np.log(PIE1 * diag).sum() - 0.5 * d_term - 0.5 * n * np.log(PIE1))
