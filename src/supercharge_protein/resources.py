"""Locate bundled cationization and anionization residue libraries."""
from __future__ import annotations

from importlib import metadata
from pathlib import Path
import sysconfig

from .modes import mode_spec, normalize_mode


def _installed_manifest(subdir: str) -> Path | None:
    """Locate bundled data files through the installation record (venv, --user, --prefix)."""
    try:
        files = metadata.distribution('supercharge-protein').files or []
    except metadata.PackageNotFoundError:
        return None
    for entry in files:
        if entry.name == 'manifest.json' and entry.parent.name == subdir and entry.parent.parent.name == 'parameters':
            path = Path(entry.locate()).resolve()
            if path.is_file():
                return path
    return None


def default_parameters(mode: str = 'cationize') -> Path:
    spec = mode_spec(normalize_mode(mode))
    subdir = spec.parameters_subdir
    source = Path(__file__).resolve().parents[2] / 'parameters' / subdir
    if (source / 'manifest.json').is_file():
        return source
    installed = _installed_manifest(subdir)
    if installed is not None:
        return installed.parent
    return Path(sysconfig.get_path('data')) / f'share/supercharge-protein/parameters/{subdir}'
