"""Human-readable TOML settings for ``supercharge-protein`` runs.

Supports both ``cationize`` and ``anionize`` modes in one unified schema, and
reads legacy ``cationize-protein`` or ``anionize-protein`` TOML files cleanly.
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

# (section, key, argparse destination, kind, comment, modes)
_ALL_FIELDS = (
    ('input', 'pdb', 'pdb', 'path', 'Prepared native PDB; or use topology + coordinates', ('cationize', 'anionize')),
    ('input', 'topology', 'topology', 'path', 'Protein-only parm7/prmtop, top, psf or OpenMM xml', ('cationize', 'anionize')),
    ('input', 'coordinates', 'coordinates', 'path', 'Coordinates matching the topology', ('cationize', 'anionize')),
    ('input', 'parameters', 'parameters', 'path', 'Residue libraries; omit for the bundled ones', ('cationize', 'anionize')),
    ('output', 'directory', 'output', 'path', 'New folder, or the same run to resume', ('cationize', 'anionize')),
    ('output', 'percentages', 'percentages', 'numbers', 'Saved levels; 0% is always saved', ('cationize', 'anionize')),
    ('output', 'formats', 'formats', 'strings', 'amber, openmm, gromacs', ('cationize', 'anionize')),
    ('output', 'export_every_step', 'export_every_step', 'bool', 'Also export and validate intermediate steps', ('cationize', 'anionize')),
    ('output', 'keep_maps', 'keep_maps', 'bool', 'Keep APBS/PBSA potential maps (cationize only)', ('cationize',)),
    ('chemistry', 'mode', 'mode', 'str', 'cationize or anionize', ('cationize', 'anionize')),
    ('chemistry', 'force_field', 'force_field', 'str', 'ff14SB, ff19SB, ff99SBildn', ('cationize', 'anionize')),
    ('chemistry', 'protonation', 'protonation', 'str', 'propka or fixed', ('cationize', 'anionize')),
    ('chemistry', 'ph', 'ph', 'float', 'PROPKA pH', ('cationize', 'anionize')),
    ('electrostatics', 'solver', 'solver', 'str', 'coulomb (built-in), apbs, pbsa', ('cationize',)),
    ('electrostatics', 'temperature_K', 'temperature', 'float', 'Kelvin', ('cationize',)),
    ('electrostatics', 'solvent_dielectric', 'solvent_dielectric', 'float', '', ('cationize',)),
    ('electrostatics', 'salt_M', 'salt', 'float', 'Monovalent salt, mol/L', ('cationize',)),
    ('electrostatics', 'probe_radius_A', 'probe_radius', 'float', 'Probe LJ half-Rmin, Å', ('cationize',)),
    ('electrostatics', 'sampling_spacing_A', 'sampling_spacing', 'float', 'Candidate lattice spacing, Å', ('cationize',)),
    ('electrostatics', 'sphere_radius_A', 'sphere_radius', 'float', 'Sampling sphere around carboxyl O, Å', ('cationize',)),
    ('electrostatics.pb', 'solute_dielectric', 'solute_dielectric', 'float', 'apbs/pbsa only', ('cationize',)),
    ('electrostatics.pb', 'ion_radius_A', 'pb_ion_radius', 'float', 'apbs/pbsa only', ('cationize',)),
    ('electrostatics.pb', 'spacing_A', 'pb_spacing', 'float', 'apbs/pbsa only', ('cationize',)),
    ('electrostatics.pb', 'nonlinear', 'pbsa_nonlinear', 'bool', 'pbsa only', ('cationize',)),
    ('electrostatics.pb', 'apbs', 'apbs', 'executable', 'Path or name of apbs', ('cationize',)),
    ('electrostatics.pb', 'pbsa', 'pbsa', 'executable', 'Path or name of pbsa', ('cationize',)),
    ('accessibility', 'probe_radius_A', 'probe_radius', 'float', 'Probe radius of the accessible volume, Å', ('anionize',)),
    ('accessibility', 'sampling_spacing_A', 'sampling_spacing', 'float', 'Candidate lattice spacing, Å', ('anionize',)),
    ('accessibility', 'sphere_radius_A', 'sphere_radius', 'float', 'Sampling sphere around the amine nitrogen, Å', ('anionize',)),
    ('minimization', 'engine', 'engine', 'str', 'openmm, amber, sander, pmemd', ('cationize', 'anionize')),
    ('minimization', 'engine_executable', 'engine_executable', 'executable', 'Serial sander or pmemd', ('cationize', 'anionize')),
    ('minimization', 'platform', 'platform', 'str', 'auto, CPU, CUDA, OpenCL, Reference', ('cationize', 'anionize')),
    ('minimization', 'threads', 'threads', 'threads', 'OpenMM CPU threads ("auto" or positive int)', ('cationize', 'anionize')),
    ('minimization', 'restraint_atoms', 'restraint_atoms', 'str', 'backbone (MD default) or heavy (crystal/docking)', ('cationize', 'anionize')),
    ('minimization', 'restraint_kcal_mol_A2', 'restraint', 'float', 'Restraint force constant in kcal/(mol Å²)', ('cationize', 'anionize')),
    ('minimization', 'tolerance_kcal_mol_A', 'tolerance', 'float', 'RMS force target', ('cationize', 'anionize')),
    ('minimization', 'max_iterations', 'max_iterations', 'int', '', ('cationize', 'anionize')),
    ('sterics', 'beam_width', 'beam_width', 'int', 'Rotamer search width', ('cationize', 'anionize')),
    ('selection', 'relaxed_ranking', 'relaxed_ranking', 'bool', 'Rank on the minimized structure at every step', ('cationize', 'anionize')),
    ('selection', 'site_order', 'site_order', 'path', 'Custom site list (A:42, chain,residue,group CSV) or saved SITE_ORDER.csv', ('cationize', 'anionize')),
)
FIELDS = tuple(row[:5] for row in _ALL_FIELDS)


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
        return float(value)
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
                parsed.append(str(item))
            elif isinstance(item, str) and item.strip():
                try:
                    decimal = Decimal(item.strip())
                except InvalidOperation as exc:
                    raise ValueError(f'Configuration key {label} has the wrong type (expected {kind})') from exc
                if not decimal.is_finite():
                    raise ValueError(f'Configuration key {label} has the wrong type (expected {kind})')
                parsed.append(item.strip())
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


def load_config(path, choices):
    """Return {argparse destination: value}; unknown keys and bad choices are errors."""
    path = Path(path)
    data = tomllib.loads(path.read_text(encoding='utf-8'))
    known = {(section, key): (destination, kind) for section, key, destination, kind, _ in FIELDS}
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
    for section, key, value in flat:
        label = f'{section}.{key}' if section else key
        if (section, key) not in known:
            raise ValueError(f'Unknown configuration key: {label}')
        if section == 'accessibility':
            has_accessibility = True
        if section in {'electrostatics', 'electrostatics.pb'}:
            has_electrostatics = True
        destination, kind = known[section, key]
        converted = _convert(value, kind, label, path.resolve().parent)
        allowed = choices.get(destination)
        if allowed:
            for item in converted if isinstance(converted, list) else [converted]:
                if item not in allowed:
                    raise ValueError(f'Configuration key {label}: {item!r} is not one of {", ".join(allowed)}')
        values[destination] = converted
    if 'mode' not in values:
        if has_accessibility and not has_electrostatics:
            values['mode'] = 'anionize'
        elif has_electrostatics and not has_accessibility:
            values['mode'] = 'cationize'
    return values


def _literal(value, kind):
    if kind == 'bool':
        return 'true' if value else 'false'
    if kind == 'threads':
        return repr(value) if isinstance(value, int) and not isinstance(value, bool) else json.dumps(str(value))
    if kind in {'int', 'float'}:
        return repr(value)
    if kind == 'numbers':
        return '[' + ', '.join(str(v) for v in value) + ']'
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
    """Return annotated TOML for the selected mode; unset keys are written as comments."""
    resolved_mode = normalize_mode(mode or values.get('mode') or 'cationize')
    heading = title or f'supercharge-protein {resolved_mode} run settings'
    lines = [
        f'# {heading}',
        f'# Use with: supercharge-protein {resolved_mode} --config FILE',
        '# Command-line flags override this file.',
    ]
    current = None
    for section, key, destination, kind, comment, modes in _ALL_FIELDS:
        if resolved_mode not in modes:
            continue
        if section != current:
            lines += ['', f'[{section}]']
            current = section
        value = resolved_mode if (section, key) == ('chemistry', 'mode') else values.get(destination)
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
