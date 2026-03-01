"""Co-classification matrix wrapper around ``bct.agreement``."""
from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike

import bct


def agreement(partitions: ArrayLike) -> np.ndarray:
    arr = np.array(partitions, dtype=int)
    if arr.ndim == 1:
        arr = arr[:, None]
    if arr.ndim != 2:
        raise ValueError("partitions must be 1-D or 2-D")
    return np.array(bct.agreement(arr), dtype=float)
