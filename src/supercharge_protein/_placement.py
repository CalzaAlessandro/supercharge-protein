"""Reproducible hydrogen and missing-atom placement.

OpenMM starts new hydrogens from ``random.random()`` offsets and relaxes them on
the default platform, so identical inputs gave coordinates differing by Å-scale
amounts from run to run. A fixed seed plus the Reference platform removes both
sources without touching any force field or later minimization.
"""
from contextlib import contextmanager
import random


@contextmanager
def reproducible_placement(seed=0):
    """Yield a deterministic placement platform (CPU Threads=1, else Reference) with fixed seed."""
    from openmm import Platform

    state = random.getstate()
    random.seed(seed)
    cpu = None
    previous_threads = None
    try:
        try:
            cpu = Platform.getPlatformByName('CPU')
            previous_threads = cpu.getPropertyDefaultValue('Threads')
            cpu.setPropertyDefaultValue('Threads', '1')
            platform = cpu
        except Exception:
            platform = Platform.getPlatformByName('Reference')
        yield platform
    finally:
        if cpu is not None and previous_threads is not None:
            cpu.setPropertyDefaultValue('Threads', previous_threads)
        random.setstate(state)
