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
    if (mode or '').strip().lower() == 'mixed':
        subdir = 'mixed'
    else:
        spec = mode_spec(normalize_mode(mode))
        subdir = spec.parameters_subdir
    source = Path(__file__).resolve().parents[2] / 'parameters' / subdir
    if (source / 'manifest.json').is_file():
        return source
    installed = _installed_manifest(subdir)
    if installed is not None:
        return installed.parent
    return Path(sysconfig.get_path('data')) / f'share/supercharge-protein/parameters/{subdir}'


def mixed_parameters(folder: str | Path | None = None) -> Path | None:
    """Locate the mixed bivalent template library (sibling directory first, else bundled default)."""
    if folder is not None:
        sibling = Path(folder).resolve().parent / 'mixed'
        if (sibling / 'manifest.json').is_file():
            return sibling
    bundled = default_parameters('mixed')
    if (bundled / 'manifest.json').is_file():
        return bundled
    return None


def companion_parameters(folder: str | Path | None, mode: str) -> Path | None:
    """Locate the opposite-mode residue library (sibling directory first, else bundled default)."""
    resolved = normalize_mode(mode)
    other = 'anionize' if resolved == 'cationize' else 'cationize'
    if folder is not None:
        sibling = Path(folder).resolve().parent / other
        if (sibling / 'manifest.json').is_file():
            return sibling
    bundled = default_parameters(other)
    if (bundled / 'manifest.json').is_file():
        return bundled
    return None
