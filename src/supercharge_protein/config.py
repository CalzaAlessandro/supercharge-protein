"""Human-readable TOML settings for ``supercharge-protein`` runs.

Supports ``cationize``, ``anionize``, and ``mix`` workflows in one unified schema.
"""
from __future__ import annotations

from decimal import Decimal, InvalidOperation
import itertools
import json
import math
import os
from pathlib import Path
import tomllib

from .modes import normalize_mode

_ALL_MODES = ('cationize', 'anionize', 'mix')
_SINGLE_MODES = ('cationize', 'anionize')

# (section, key, argparse destination, kind, comment, modes)
_ALL_FIELDS = (
    ('input', 'pdb', 'pdb', 'path', 'Prepared native PDB; or use topology + coordinates', _ALL_MODES),
    ('input', 'topology', 'topology', 'path', 'Protein-only parm7/prmtop, top, psf or OpenMM xml', _ALL_MODES),
    ('input', 'coordinates', 'coordinates', 'path', 'Coordinates matching the topology', _ALL_MODES),
    ('input', 'parameters', 'parameters', 'path', 'Custom residue library directory; omit for bundled library', _SINGLE_MODES),
    ('input', 'cationize_parameters', 'cationize_parameters', 'path', 'Custom cationize library directory; omit for bundled', ('mix',)),
    ('input', 'anionize_parameters', 'anionize_parameters', 'path', 'Custom anionize library directory; omit for bundled', ('mix',)),
    ('input', 'mixed_parameters', 'mixed_parameters', 'path', 'Custom mixed bivalent library directory; omit for bundled', ('mix',)),
    ('output', 'directory', 'output', 'path', 'New folder, or the same run to resume', _ALL_MODES),
    ('output', 'percentages', 'percentages', 'numbers', 'Saved levels; 0% is always saved', _SINGLE_MODES),
    ('output', 'formats', 'formats', 'strings', 'amber (default), openmm, gromacs', _ALL_MODES),
    ('output', 'export_every_step', 'export_every_step', 'bool', 'Also export and validate intermediate steps', _ALL_MODES),
    ('output', 'keep_maps', 'keep_maps', 'bool', 'Keep APBS/PBSA potential maps', ('cationize', 'mix')),
    ('mix', 'cationize', 'cationize', 'percent', 'Target percentage of carboxyl groups to cationize (0..100)', ('mix',)),
    ('mix', 'anionize', 'anionize', 'percent', 'Target percentage of amine groups to anionize (0..100)', ('mix',)),
    ('mix', 'order', 'order', 'str', 'alternate (default), cationize-first, or anionize-first', ('mix',)),
    ('mix', 'start_with', 'start_with', 'str', 'First chemistry for alternate: cationize (default) or anionize', ('mix',)),
    ('chemistry', 'force_field', 'force_field', 'str', 'ff14SB (default), ff19SB, ff99SBildn', _ALL_MODES),
    ('chemistry', 'protonation', 'protonation', 'str', 'propka (default) or fixed', _ALL_MODES),
    ('chemistry', 'ph', 'ph', 'float', 'PROPKA pH (default: 7.4)', _ALL_MODES),
    ('electrostatics', 'solver', 'solver', 'str', 'coulomb (default, built-in), apbs, pbsa', ('cationize', 'mix')),
    ('electrostatics', 'temperature_K', 'temperature', 'float', 'Kelvin', ('cationize', 'mix')),
    ('electrostatics', 'solvent_dielectric', 'solvent_dielectric', 'float', '', ('cationize', 'mix')),
    ('electrostatics', 'salt_M', 'salt', 'float', 'Monovalent salt, mol/L', ('cationize', 'mix')),
    ('electrostatics', 'probe_radius_A', 'probe_radius', 'float', 'Probe LJ half-Rmin, Å (default: 1.369)', ('cationize',)),
    ('electrostatics', 'cationize_probe_radius_A', 'cationize_probe_radius', 'float', 'Cationize probe radius, Å (default: 1.369)', ('mix',)),
    ('electrostatics', 'sampling_spacing_A', 'sampling_spacing', 'float', 'Candidate lattice spacing, Å', ('cationize', 'mix')),
    ('electrostatics', 'sphere_radius_A', 'sphere_radius', 'float', 'Sampling sphere around candidate groups, Å', ('cationize', 'mix')),
    ('electrostatics.pb', 'solute_dielectric', 'solute_dielectric', 'float', 'apbs/pbsa only', ('cationize', 'mix')),
    ('electrostatics.pb', 'ion_radius_A', 'pb_ion_radius', 'float', 'apbs/pbsa only', ('cationize', 'mix')),
    ('electrostatics.pb', 'spacing_A', 'pb_spacing', 'float', 'PB fine-grid spacing, Å (apbs/pbsa only)', ('cationize', 'mix')),
    ('electrostatics.pb', 'nonlinear', 'pbsa_nonlinear', 'bool', 'pbsa only', ('cationize', 'mix')),
    ('electrostatics.pb', 'apbs', 'apbs', 'executable', 'Path or name of apbs', ('cationize', 'mix')),
    ('electrostatics.pb', 'pbsa', 'pbsa', 'executable', 'Path or name of pbsa', ('cationize', 'mix')),
    ('accessibility', 'probe_radius_A', 'probe_radius', 'float', 'Accessible-volume probe radius, Å (default: 1.4)', ('anionize',)),
    ('accessibility', 'anionize_probe_radius_A', 'anionize_probe_radius', 'float', 'Anionize probe radius, Å (default: 1.4)', ('mix',)),
    ('accessibility', 'sampling_spacing_A', 'sampling_spacing', 'float', 'Candidate lattice spacing, Å', ('anionize',)),
    ('accessibility', 'sphere_radius_A', 'sphere_radius', 'float', 'Sampling sphere around amine nitrogen, Å', ('anionize',)),
    ('minimization', 'engine', 'engine', 'str', 'openmm (default), amber, sander, pmemd', _ALL_MODES),
    ('minimization', 'engine_executable', 'engine_executable', 'executable', 'Serial sander or pmemd path', _ALL_MODES),
    ('minimization', 'platform', 'platform', 'str', 'auto (default), CPU, CUDA, OpenCL, Reference', _ALL_MODES),
    ('minimization', 'threads', 'threads', 'threads', 'OpenMM CPU threads ("auto" or positive int)', _ALL_MODES),
    ('minimization', 'restraint_atoms', 'restraint_atoms', 'str', 'backbone (default, MD), heavy (docking), or none (unrestrained)', _ALL_MODES),
    ('minimization', 'restraint_k_kcal_mol_A2', 'restraint_k', 'float', 'Restraint force constant, kcal/(mol Å²)', _ALL_MODES),
    ('minimization', 'min_tolerance_kcal_mol_A', 'min_tolerance', 'float', 'RMS force tolerance, kcal/(mol Å)', _ALL_MODES),
    ('minimization', 'min_steps', 'min_steps', 'int', 'Maximum minimizer steps', _ALL_MODES),
    ('sterics', 'beam_width', 'beam_width', 'int', 'Rotamer search width', _ALL_MODES),
    ('selection', 'rerank_each_step', 'rerank_each_step', 'bool', 'Re-rank on the minimized structure at every step', _ALL_MODES),
    ('selection', 'site_order', 'site_order', 'path', 'Custom site list (A:42, CSV) or saved SITE_ORDER.csv', _SINGLE_MODES),
    ('selection', 'cationize_site_order', 'cationize_site_order', 'path', 'Custom cationize site order file', ('mix',)),
    ('selection', 'anionize_site_order', 'anionize_site_order', 'path', 'Custom anionize site order file', ('mix',)),
)
FIELDS = tuple(row[:5] for row in _ALL_FIELDS)

# Backward-compatible TOML key aliases from earlier configs
_LEGACY_ALIASES = {
    ('chemistry', 'mode'): ('mode', 'str'),
    ('minimization', 'restraint_kcal_mol_A2'): ('restraint_k', 'float'),
    ('minimization', 'tolerance_kcal_mol_A'): ('min_tolerance', 'float'),
    ('minimization', 'max_iterations'): ('min_steps', 'int'),
    ('selection', 'relaxed_ranking'): ('rerank_each_step', 'bool'),
}


def _convert(value, kind, label, base):
    number = isinstance(value, (int, float)) and not isinstance(value, bool)
    if kind == 'bool' and isinstance(value, bool):
        return value
    if kind == 'int' and isinstance(value, int) and not isinstance(value, bool):
        return value
    if kind == 'threads':
        if value == 'auto' or (isinstance(value, int) and not isinstance(value, bool) and value >= 1):
            return value
        raise ValueError(f'Configuration key {label} has the wrong type (expected {kind})')
    if kind == 'float' and number:
        parsed = float(value)
        if not math.isfinite(parsed):
            raise ValueError(f'Configuration key {label} must be finite')
        return parsed
    if kind == 'percent':
        if isinstance(value, bool):
            raise ValueError(f'Configuration key {label} has the wrong type (expected percentage)')
        text = str(value).strip()
        try:
            dec = Decimal(text)
        except InvalidOperation as exc:
            raise ValueError(f'Configuration key {label} has the wrong type (expected percentage)') from exc
        if not dec.is_finite() or not 0 <= dec <= 100:
            raise ValueError(f'Configuration key {label} must be between 0 and 100')
        return '0' if dec == 0 else format(dec.normalize(), 'f')
    if kind == 'str' and isinstance(value, str):
        return value
    if kind == 'strings' and isinstance(value, list) and value and all(isinstance(v, str) for v in value):
        return value
    if kind == 'numbers' and isinstance(value, list) and value:
        parsed = []
        for item in value:
            if isinstance(item, bool):
                raise ValueError(f'Configuration key {label} has the wrong type (expected {kind})')
            if isinstance(item, (int, float)) and math.isfinite(item):
                parsed.append('0' if item == 0 else str(item))
            elif isinstance(item, str) and item.strip():
                try:
                    decimal = Decimal(item.strip())
                except InvalidOperation as exc:
                    raise ValueError(f'Configuration key {label} has the wrong type (expected {kind})') from exc
                if not decimal.is_finite():
                    raise ValueError(f'Configuration key {label} has the wrong type (expected {kind})')
                parsed.append('0' if decimal == 0 else item.strip())
            else:
                raise ValueError(f'Configuration key {label} has the wrong type (expected {kind})')
        return parsed
    if kind in {'path', 'executable'} and isinstance(value, str) and value:
        if kind == 'executable' and Path(value).name == value:
            return value
        path = Path(value).expanduser()
        path = path if path.is_absolute() else (base / path).resolve()
        return path if kind == 'path' else str(path)
    raise ValueError(f'Configuration key {label} has the wrong type (expected {kind})')


def load_config(path, choices, *, mode=None):
    """Return {argparse destination: value}; unknown keys and bad choices are errors."""
    path = Path(path)
    data = tomllib.loads(path.read_text(encoding='utf-8'))
    resolved_mode = None
    if mode is not None:
        raw_mode = str(mode).strip().lower()
        resolved_mode = 'mix' if raw_mode == 'mix' else normalize_mode(raw_mode)
    known = {(section, key): (destination, kind, modes) for section, key, destination, kind, _, modes in _ALL_FIELDS}
    for alias_key, (destination, kind) in _LEGACY_ALIASES.items():
        known[alias_key] = (destination, kind, _ALL_MODES)
    sections = {section for section, *_ in FIELDS}
    flat = []

    def walk(table, prefix):
        for key, value in table.items():
            name = f'{prefix}.{key}' if prefix else key
            if isinstance(value, dict) and name in sections:
                walk(value, name)
            else:
                flat.append((prefix, key, value))

    walk(data, '')
    values = {}
    has_accessibility = False
    has_electrostatics = False
    has_mix = False
    for section, key, value in flat:
        label = f'{section}.{key}' if section else key
        if (section, key) not in known:
            raise ValueError(f'Unknown configuration key: {label}')
        destination, kind, allowed_modes = known[section, key]
        if resolved_mode is not None and resolved_mode not in allowed_modes:
            raise ValueError(f'Configuration key {label} is not valid for {resolved_mode!r} mode')
        if section == 'accessibility':
            has_accessibility = True
        if section in {'electrostatics', 'electrostatics.pb'}:
            has_electrostatics = True
        if section == 'mix':
            has_mix = True
        converted = _convert(value, kind, label, path.resolve().parent)
        allowed = choices.get(destination)
        if allowed:
            for item in converted if isinstance(converted, list) else [converted]:
                if item not in allowed:
                    raise ValueError(f'Configuration key {label}: {item!r} is not one of {", ".join(allowed)}')
        values[destination] = converted
    if 'mode' not in values:
        if has_mix:
            values['mode'] = 'mix'
        elif has_accessibility and not has_electrostatics:
            values['mode'] = 'anionize'
        elif has_electrostatics and not has_accessibility:
            values['mode'] = 'cationize'
    return values


def _format_percent_literal(value):
    text = str(value).strip()
    try:
        dec = Decimal(text)
    except InvalidOperation:
        return json.dumps(text)
    if not dec.is_finite():
        return json.dumps(text)
    formatted = format(dec.normalize(), 'f')
    return '0' if formatted in {'-0', '-0.0'} else formatted


def _literal(value, kind):
    if kind == 'bool':
        return 'true' if value else 'false'
    if kind == 'threads':
        return repr(value) if isinstance(value, int) and not isinstance(value, bool) else json.dumps(str(value))
    if kind in {'int', 'float'}:
        return repr(value)
    if kind == 'percent':
        return _format_percent_literal(value)
    if kind == 'numbers':
        return '[' + ', '.join(_format_percent_literal(v) for v in value) + ']'
    if kind == 'strings':
        return '[' + ', '.join(json.dumps(str(v)) for v in value) + ']'
    return json.dumps(str(value), ensure_ascii=False)


def _portable_path(value, base_dir):
    resolved = Path(value).resolve()
    if base_dir is None:
        return resolved
    try:
        rel = os.path.relpath(resolved, Path(base_dir).resolve())
    except ValueError:
        return resolved
    rel_path = Path(rel)
    if not rel_path.is_absolute() and sum(1 for _ in itertools.takewhile(lambda part: part == '..', rel_path.parts)) <= 2:
        return rel_path.as_posix()
    return resolved


def render_config(values, title=None, *, base_dir=None, mode=None):
    """Return annotated TOML for ``cationize``, ``anionize``, or ``mix``."""
    raw_mode = (mode or values.get('mode') or 'cationize').strip().lower()
    resolved_mode = 'mix' if raw_mode == 'mix' else normalize_mode(raw_mode)
    heading = title or f'supercharge-protein {resolved_mode} run settings'
    lines = [
        f'# {heading}',
        f'# Use with: supercharge-protein {resolved_mode} -c FILE',
        '# Command-line flags override this file.',
    ]
    current = None
    for section, key, destination, kind, comment, modes in _ALL_FIELDS:
        if resolved_mode not in modes:
            continue
        if section != current:
            lines += ['', f'[{section}]']
            current = section
        value = values.get(destination)
        note = f'  # {comment}' if comment else ''
        if value is None:
            lines.append(f'# {key} ={note}')
        else:
            if kind == 'path':
                value = _portable_path(value, base_dir)
            lines.append(f'{key} = {_literal(value, kind)}{note}')
    return '\n'.join(lines) + '\n'


def write_new(path, text):
    """Write a configuration without replacing an existing file."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('x', encoding='utf-8') as handle:
        handle.write(text)
