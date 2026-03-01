"""Stub for ``setup_parcplot_schaefer`` requiring external viz assets."""
from __future__ import annotations

from pathlib import Path
from typing import Any, Tuple


def setup_parcplot_schaefer(nodes: int, root: Path | None = None) -> Tuple[Any, Any, str]:
    """Placeholder implementation.

    The original MATLAB function depends on the ``parc_plotter`` toolbox and
    FreeSurfer resources that are not bundled with this repository. This stub
    documents the expected inputs and raises an informative error so callers can
    hook up their local resources.
    """
    raise NotImplementedError(
        'setup_parcplot_schaefer requires the parc_plotter resources. '
        'Provide a Python implementation backed by nibabel or wrap the MATLAB '
        'toolbox via external scripts.'
    )
