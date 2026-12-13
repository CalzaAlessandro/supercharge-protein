"""Run development fits one after another, without a batch scheduler."""
from __future__ import annotations

import logging
from pathlib import Path

from .catalog import templates
from .modes import infer_mode_from_library

LOG = logging.getLogger(__name__)


def run_serial(project, names=None, *, mode=None):
    from .parameter_jobs import worker
    from .parameter_batch import collect
    project = Path(project).resolve()
    resolved_mode = infer_mode_from_library(project / 'parameters') if mode is None else mode
    available = {s['name'] for s in templates(resolved_mode) if not s.get('reused_from')}
    names = sorted(available) if names is None else list(names)
    if len(names) != len(set(names)) or not set(names).issubset(available) or not names:
        raise ValueError(f'Select unique new-fit {resolved_mode} template names')
    done = []
    try:
        for index, name in enumerate(names, 1):
            LOG.info('Parameterization %d/%d (%s): %s', index, len(names), resolved_mode, name)
            worker(project, name)
            done.append(name)
    finally:
        collect(project, mode=resolved_mode)
    return dict(mode=resolved_mode, completed=done, execution='sequential; no scheduler')
