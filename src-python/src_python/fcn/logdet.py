"""Log-determinant utilities mirroring MATLAB's ``logdet.m``."""
from __future__ import annotations

from typing import Literal

import numpy as np
from numpy.typing import ArrayLike


def logdet(matrix: ArrayLike, method: Literal["chol", "lu"] | None = "chol") -> float:
    """Return ``log(det(matrix))`` using a numerically stable factorisation.

    Parameters
    ----------
    matrix:
        Square array-like structure.
    method:
        ``"chol"`` (default) mimics the MATLAB code path for positive definite
        matrices, whereas ``"lu"`` falls back to an LU-style factorisation using
        ``numpy.linalg.slogdet``. ``None`` aliases to ``"lu"`` for convenience.
    """
    arr = np.array(matrix, dtype=float, copy=False)
    if arr.ndim != 2 or arr.shape[0] != arr.shape[1]:
        raise ValueError("matrix must be a square 2-D array")

    meth = "lu" if method in (None, "lu") else method
    if meth == "chol":
        try:
            chol = np.linalg.cholesky(arr)
        except np.linalg.LinAlgError as exc:  # pragma: no cover - parity with MATLAB warning
            raise np.linalg.LinAlgError("Matrix is not positive definite") from exc
        return float(2.0 * np.log(np.diag(chol)).sum())

    if meth != "lu":
        raise ValueError(f"Unknown method {method!r}")

    sign, log_abs_det = np.linalg.slogdet(arr)
    if sign == 0:
        return float('-inf')
    return float(log_abs_det)
