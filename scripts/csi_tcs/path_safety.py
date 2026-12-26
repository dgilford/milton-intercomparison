"""Refuse to write outside a given folder."""
from __future__ import annotations

from pathlib import Path


def ensure_within_dir(path: Path, root: Path) -> Path:
    root_resolved = root.resolve()
    path_resolved = path.resolve()
    try:
        path_resolved.relative_to(root_resolved)
    except ValueError as exc:
        raise ValueError(
            f"Refusing to write outside repo-local root. path={path_resolved} root={root_resolved}"
        ) from exc
    return path_resolved

