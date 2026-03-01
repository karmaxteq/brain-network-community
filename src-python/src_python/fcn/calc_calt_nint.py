"""Compute C_alt and integration curves using subset sampling."""
from __future__ import annotations

from itertools import combinations
from math import comb
from typing import Iterable, Optional

import numpy as np
from numpy.typing import ArrayLike

from .calc_i_alt import calc_i_alt
from ..utils.rng import get_rng


def _iter_subsets(n: int, level: int, nth: int, rng: np.random.Generator) -> Iterable[np.ndarray]:
    """Iterate subsets of size `level`, sampling when combinations are large."""
    total = comb(n, level)
    if total < nth:
        # Enumerate all subsets when the total is manageable.
        for subset in combinations(range(n), level):
            yield np.fromiter(subset, dtype=int)
        return

    # Otherwise draw random subsets.
    for _ in range(nth):
        yield rng.permutation(n)[:level]


def calc_calt_nint(
    cov: ArrayLike,
    nth: int,
    rng: Optional[np.random.Generator] = None,
) -> tuple[float, np.ndarray, np.ndarray]:
    """Compute C_alt, level-wise I values, and the upper bound curve."""
    mat = np.array(cov, dtype=float, copy=False)
    if mat.ndim != 2 or mat.shape[0] != mat.shape[1]:
        raise ValueError("covariance must be a square 2-D array")

    n = mat.shape[0]
    generator = rng if rng is not None else get_rng()

    # Total integration value.
    i_n = calc_i_alt(mat)
    
    # Initialize level curves.
    i_lvl = np.zeros(n, dtype=float)
    i_lvl[0] = 0.0  # Level 1 is defined as 0.
    i_lvl_max = np.zeros(n, dtype=float)
    i_lvl_max[0] = i_n / n  # Upper bound for level 1.

    # Sample subsets for each level.
    for level in range(2, n):
        accum = 0.0
        count = 0
        
        # Average I over subsets of the given size.
        for subset in _iter_subsets(n, level, nth, generator):
            sub = mat[np.ix_(subset, subset)]
            accum += calc_i_alt(sub)
            count += 1
            
        idx = level - 1
        i_lvl[idx] = accum / max(count, 1)  # Mean over sampled subsets.
        i_lvl_max[idx] = (level / n) * i_n  # Linear upper bound.

    # Level n equals the full I value.
    i_lvl[-1] = i_n
    i_lvl_max[-1] = i_n

    # C_alt is the area between the curves.
    cn = float(np.sum(i_lvl_max - i_lvl))
    return cn, i_lvl, i_lvl_max
