"""I/O helpers bridging MATLAB ``.mat`` files and NumPy structures."""
from __future__ import annotations

from pathlib import Path
from typing import Any, Mapping, MutableMapping

import numpy as np
import scipy.io


MAT_READ_KWARGS = dict(squeeze_me=True, struct_as_record=False)


def load_mat(path: str | Path) -> dict[str, Any]:
    """Load a MATLAB ``.mat`` file with defaults mirroring MATLAB scripts."""
    return scipy.io.loadmat(str(path), **MAT_READ_KWARGS)


def save_mat(path: str | Path, data: Mapping[str, Any]) -> None:
    """Persist a mapping to MATLAB ``.mat`` format with compression."""
    scipy.io.savemat(str(path), dict(data), do_compression=True)


def ensure_dir(path: str | Path) -> Path:
    """Create *path* if it does not exist and return it as ``Path``."""
    p = Path(path)
    p.mkdir(parents=True, exist_ok=True)
    return p
