"""Accept paths written when the CSI: TCs workflow was a separate project."""
from __future__ import annotations

from pathlib import Path


LEGACY_PREFIX = "csi_tcs_gather_and_analyze"


def normalize_repo_path(path: Path) -> Path:
    """Strip the old standalone CSI subproject prefix when present."""

    parts = path.parts
    if parts and parts[0] == LEGACY_PREFIX:
        return Path(*parts[1:])
    return path
