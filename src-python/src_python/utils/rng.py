"""Random number generator utilities for MATLAB parity."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np


@dataclass
class RNGConfig:
    seed: Optional[int] = None
    bit_generator: str = "PCG64"

    def create(self) -> np.random.Generator:
        bitgen_cls = getattr(np.random, self.bit_generator, None)
        if bitgen_cls is None:
            raise ValueError(f"Unknown bit generator {self.bit_generator!r}")
        return np.random.Generator(bitgen_cls(self.seed))


_DEFAULT_RNG = np.random.default_rng()


def get_rng(seed: Optional[int] = None) -> np.random.Generator:
    """Return a global generator if seed is ``None`` else a fresh generator."""
    if seed is None:
        return _DEFAULT_RNG
    return np.random.default_rng(seed)
