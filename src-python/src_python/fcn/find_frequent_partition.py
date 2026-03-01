"""Translation of MATLAB's ``find_FrequentPartition`` utility."""
from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike

from .partition_distance import partition_distance


def find_frequent_partition(partitions: ArrayLike) -> tuple[np.ndarray, np.ndarray | int]:
    arr = np.array(partitions, dtype=int)
    if arr.ndim == 2:
        vi, _ = partition_distance(arr)
        sums = vi.sum(axis=1)
        idx = int(np.argmin(sums))
        return arr[:, idx], idx

    if arr.ndim == 3:
        n_nodes, n_layers, _ = arr.shape
        freq = np.zeros((n_nodes, n_layers), dtype=int)
        positions = np.zeros(n_layers, dtype=int)
        for layer in range(n_layers):
            curr = arr[:, layer, :]
            vi, _ = partition_distance(curr)
            sums = vi.sum(axis=1)
            idx = int(np.argmin(sums))
            freq[:, layer] = curr[:, idx]
            positions[layer] = idx
        return freq, positions

    raise ValueError("partitions must be a 2-D or 3-D array")
