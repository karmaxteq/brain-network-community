"""Label alignment between partitions."""
from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike
from scipy.optimize import linear_sum_assignment


def get_aligned_partitions(c1: ArrayLike, c2: ArrayLike) -> np.ndarray:
    arr1 = np.array(c1, dtype=int).reshape(-1)
    arr2 = np.array(c2, dtype=int).reshape(-1)
    if arr1.size != arr2.size:
        raise ValueError("partitions must have the same number of elements")

    labels1 = np.unique(arr1)
    labels2 = np.unique(arr2)

    contingency = np.zeros((labels1.size, labels2.size), dtype=float)
    for i, lab1 in enumerate(labels1):
        mask1 = arr1 == lab1
        for j, lab2 in enumerate(labels2):
            contingency[i, j] = np.sum(arr2[mask1] == lab2)

    if contingency.size:
        row_ind, col_ind = linear_sum_assignment(-contingency)
        mapping = {labels2[j]: labels1[i] for i, j in zip(row_ind, col_ind)}
    else:
        mapping = {}

    next_label = int(labels1.max()) + 1 if labels1.size else 1
    aligned = np.empty_like(arr2)
    for idx, lab in enumerate(arr2):
        if lab in mapping:
            aligned[idx] = mapping[lab]
        else:
            aligned[idx] = next_label
            mapping[lab] = next_label
            next_label += 1

    return aligned.reshape(c2.shape)
