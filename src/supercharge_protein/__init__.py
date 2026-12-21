"""Unified progressive protein cationization and anionization."""
from importlib.metadata import PackageNotFoundError, version as _pkg_version

try:
    __version__ = _pkg_version('supercharge-protein')
except PackageNotFoundError:
    __version__ = '1.0.0'
