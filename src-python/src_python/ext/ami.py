"""Adjusted mutual information convenience wrappers."""
from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike

from sklearn.metrics import adjusted_mutual_info_score


def ami(x: ArrayLike, y: ArrayLike) -> float:
    labels_x = np.array(x, dtype=int).reshape(-1)
    labels_y = np.array(y, dtype=int).reshape(-1)
    if labels_x.size != labels_y.size:
        raise ValueError("AMI inputs must have the same length")
    return float(adjusted_mutual_info_score(labels_x, labels_y))
