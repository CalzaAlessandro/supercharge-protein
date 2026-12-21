"""Protein force-field profiles and explicit transfer of custom RESP products.

OpenMM is an engine, not a force field. Product RESP charges are retained across
profiles; alternate profiles transfer native protein parameters by analogy.
ff19SB backbone type identity is inherited from the parent residue so CMAP is
not silently lost when the product has a new three-letter residue name.
"""
from __future__ import annotations

from functools import lru_cache
import math
import os
from pathlib import Path
import re
import stat
import xml.etree.ElementTree as E

from .modes import infer_mode_from_library, mode_spec

_PROFILES = {
    'ff14SB': dict(xml='amber14/protein.ff14SB.xml', water='TIP3P', cmap=False),
    'ff19SB': dict(xml='amber19/protein.ff19SB.xml', water='OPC', cmap=True),
    'ff99SBildn': dict(xml='amber99sbildn.xml', water='TIP3P', cmap=False),
}


def profile(name):
    if name not in _PROFILES:
        raise ValueError('Unknown protein force field: ' + str(name))
    return dict(name=name, **_PROFILES[name])


def data_directory():
    import openmm.app
    return Path(openmm.app.__file__).parent / 'data'


def force_field_status(name):
    spec = profile(name)
    try:
        exists = (data_directory() / spec['xml']).is_file()
    except ImportError:
        exists = False
    return dict(
        **spec,
        available=exists,
        parameter_family='Amber protein + fixed custom RESP charges + JC/ZC torsion frcmod',
        validation_scope='ff14SB/ff19SB/ff99SBildn capped-model and Amber 25 tleap checks across all 63 templates',
    )


@lru_cache(maxsize=16)
def _parsed_native_xml(path_str, mtime_ns, size):
    """Cache read-only native force-field XML trees keyed by file stamp."""
    return E.parse(path_str).getroot()


def _element_for_mass(mass):
    table = (
        (1.008, 'H'), (12.01, 'C'), (14.01, 'N'), (16.00, 'O'),
        (19.00, 'F'), (30.97, 'P'), (32.06, 'S'), (35.45, 'Cl'),
        (79.90, 'Br'), (126.90, 'I'),
    )
    nearest = min(table, key=lambda item: abs(item[0] - mass))
    if abs(nearest[0] - mass) > 1.5:
        raise ValueError(f'Unsupported custom atom type mass in frcmod: {mass}')
    return nearest[1]


_FRCMOD_FLOAT = r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?'
_FRCMOD_BOND_RE = re.compile(rf'^([A-Za-z0-9*+ ]{{2}})-([A-Za-z0-9*+ ]{{2}})\s+({_FRCMOD_FLOAT})\s+({_FRCMOD_FLOAT})')
_FRCMOD_ANGLE_RE = re.compile(
    rf'^([A-Za-z0-9*+ ]{{2}})-([A-Za-z0-9*+ ]{{2}})-([A-Za-z0-9*+ ]{{2}})\s+({_FRCMOD_FLOAT})\s+({_FRCMOD_FLOAT})'
)
_FRCMOD_DIHE_RE = re.compile(
    rf'^([A-Za-z0-9*+ ]{{2}})-([A-Za-z0-9*+ ]{{2}})-([A-Za-z0-9*+ ]{{2}})-([A-Za-z0-9*+ ]{{2}})'
    rf'\s+({_FRCMOD_FLOAT})\s+({_FRCMOD_FLOAT})\s+({_FRCMOD_FLOAT})\s+({_FRCMOD_FLOAT})'
)
_FRCMOD_IMPROPER_RE = re.compile(
    rf'^([A-Za-z0-9*+ ]{{2}})-([A-Za-z0-9*+ ]{{2}})-([A-Za-z0-9*+ ]{{2}})-([A-Za-z0-9*+ ]{{2}})'
    rf'\s+({_FRCMOD_FLOAT})\s+({_FRCMOD_FLOAT})\s+({_FRCMOD_FLOAT})'
)
_FRCMOD_HEADERS = {
    'MASS': 'MASS',
    'BOND': 'BOND',
    'ANGL': 'ANGLE',
    'DIHE': 'DIHE',
    'IMPR': 'IMPROPER',
    'NONB': 'NONB',
}
_FRCMOD_SKIP_HEADERS = {'HBON', 'CMAP', 'MOD4', 'REMA', 'END'}


def _parse_frcmod(path):
    """Parse MASS, BOND, ANGLE, DIHE, IMPROPER, and NONB sections from an Amber frcmod file."""
    path = Path(path)
    sections = {'MASS': [], 'BOND': [], 'ANGLE': [], 'DIHE': [], 'IMPROPER': [], 'NONB': []}
    current = None
    lines = path.read_text(encoding='utf-8').splitlines()
    for lineno, line in enumerate(lines[1:], 2):
        stripped = line.strip()
        if not stripped:
            continue
        head = stripped.split()[0].upper()
        head4 = head[:4]
        if head4 in _FRCMOD_HEADERS and '-' not in head:
            current = _FRCMOD_HEADERS[head4]
            continue
        if (head in _FRCMOD_SKIP_HEADERS or head4 in _FRCMOD_SKIP_HEADERS) and '-' not in head:
            current = None
            continue
        if not current:
            continue
        if current == 'MASS':
            parts = stripped.split()
            if len(parts) < 2:
                raise ValueError(f'{path.name}:{lineno}: malformed MASS entry: {stripped!r}')
            try:
                mass = float(parts[1])
            except ValueError as exc:
                raise ValueError(f'{path.name}:{lineno}: malformed MASS entry: {stripped!r}') from exc
            sections['MASS'].append((parts[0], mass))
        elif current == 'BOND':
            m = _FRCMOD_BOND_RE.match(line)
            if not m:
                raise ValueError(f'{path.name}:{lineno}: malformed BOND entry: {stripped!r}')
            sections['BOND'].append((m.group(1).strip(), m.group(2).strip(), float(m.group(3)), float(m.group(4))))
        elif current == 'ANGLE':
            m = _FRCMOD_ANGLE_RE.match(line)
            if not m:
                raise ValueError(f'{path.name}:{lineno}: malformed ANGLE entry: {stripped!r}')
            sections['ANGLE'].append((m.group(1).strip(), m.group(2).strip(), m.group(3).strip(),
                                      float(m.group(4)), float(m.group(5))))
        elif current == 'DIHE':
            m = _FRCMOD_DIHE_RE.match(line)
            if not m:
                raise ValueError(f'{path.name}:{lineno}: malformed DIHE entry: {stripped!r}')
            idivf = float(m.group(5))
            pk, phase_deg, pn = float(m.group(6)), float(m.group(7)), float(m.group(8))
            if not all(math.isfinite(v) for v in (idivf, pk, phase_deg, pn)) or idivf <= 0:
                raise ValueError(f'{path.name}:{lineno}: invalid DIHE numeric values: {stripped!r}')
            if abs(int(round(pn))) == 0:
                raise ValueError(f'{path.name}:{lineno}: DIHE periodicity must be nonzero: {stripped!r}')
            sections['DIHE'].append((
                (m.group(1).strip(), m.group(2).strip(), m.group(3).strip(), m.group(4).strip()),
                idivf, pk, phase_deg, pn,
            ))
        elif current == 'IMPROPER':
            m = _FRCMOD_IMPROPER_RE.match(line)
            if not m:
                raise ValueError(f'{path.name}:{lineno}: malformed IMPROPER entry: {stripped!r}')
            pk, phase_deg, pn = float(m.group(5)), float(m.group(6)), float(m.group(7))
            if not all(math.isfinite(v) for v in (pk, phase_deg, pn)):
                raise ValueError(f'{path.name}:{lineno}: invalid IMPROPER numeric values: {stripped!r}')
            if abs(int(round(pn))) == 0:
                raise ValueError(f'{path.name}:{lineno}: IMPROPER periodicity must be nonzero: {stripped!r}')
            sections['IMPROPER'].append((
                (m.group(1).strip(), m.group(2).strip(), m.group(3).strip(), m.group(4).strip()),
                pk, phase_deg, pn,
            ))
        elif current == 'NONB':
            parts = stripped.split()
            if len(parts) < 3:
                raise ValueError(f'{path.name}:{lineno}: malformed NONB entry: {stripped!r}')
            try:
                rmin, eps = float(parts[1]), float(parts[2])
            except ValueError as exc:
                raise ValueError(f'{path.name}:{lineno}: malformed NONB entry: {stripped!r}') from exc
            sections['NONB'].append((parts[0], rmin, eps))
    return sections


def load_frcmod_bundle(folder):
    """Merge any bundled *.frcmod files in ``folder``."""
    merged = {'MASS': [], 'BOND': [], 'ANGLE': [], 'DIHE': [], 'IMPROPER': [], 'NONB': []}
    for path in sorted(Path(folder).glob('*.frcmod')):
        parsed = _parse_frcmod(path)
        for key in merged:
            merged[key].extend(parsed[key])
    return merged


def append_frcmod_xml(root, bundle, native, *, include_nonbonded=True):
    """Append custom atom types and bonded/torsion terms from ``bundle`` to an OpenMM ForceField XML."""
    if not any(bundle.values()):
        return {}, {}
    native_types = list(native.find('AtomTypes'))
    class_prefix = 'protein-' if any((t.get('class') or '').startswith('protein-') for t in native_types) else ''
    type_prefix = 'protein-' if any((t.get('name') or '').startswith('protein-') for t in native_types) else ''

    def cls(token):
        return '' if token == 'X' else class_prefix + token

    atom_types_el = root.find('AtomTypes')
    if atom_types_el is None:
        atom_types_el = E.SubElement(root, 'AtomTypes')
    extra_types, extra_nb = {}, {}
    seen_mass = {}
    for name, mass in bundle['MASS']:
        if name in seen_mass:
            if abs(seen_mass[name] - mass) > 1e-6:
                raise ValueError(f'Conflicting MASS entry for atom type {name!r} across frcmod files')
            continue
        seen_mass[name] = mass
        tname = type_prefix + name
        el = E.SubElement(atom_types_el, 'Type', name=tname, **{'class': class_prefix + name},
                          element=_element_for_mass(mass), mass=f'{mass:.4f}')
        extra_types[tname] = el

    if bundle['BOND']:
        bonds_el = root.find('HarmonicBondForce')
        if bonds_el is None:
            bonds_el = E.SubElement(root, 'HarmonicBondForce')
        seen_bonds = {}
        for a, b, k_amber, req in bundle['BOND']:
            canon = min((a, b), (b, a))
            if canon in seen_bonds:
                prev_k, prev_req = seen_bonds[canon]
                if abs(prev_k - k_amber) > 1e-6 or abs(prev_req - req) > 1e-6:
                    raise ValueError(f'Conflicting BOND entry for {canon[0]}-{canon[1]} across frcmod files')
                continue
            seen_bonds[canon] = (k_amber, req)
            E.SubElement(bonds_el, 'Bond', class1=cls(a), class2=cls(b),
                         length=f'{req * 0.1:.6f}', k=f'{k_amber * 836.8:.6f}')

    if bundle['ANGLE']:
        angles_el = root.find('HarmonicAngleForce')
        if angles_el is None:
            angles_el = E.SubElement(root, 'HarmonicAngleForce')
        seen_angles = {}
        for a, b, c, k_amber, deg in bundle['ANGLE']:
            canon = min((a, b, c), (c, b, a))
            if canon in seen_angles:
                prev_k, prev_deg = seen_angles[canon]
                if abs(prev_k - k_amber) > 1e-6 or abs(prev_deg - deg) > 1e-6:
                    raise ValueError(f'Conflicting ANGLE entry for {canon[0]}-{canon[1]}-{canon[2]} across frcmod files')
                continue
            seen_angles[canon] = (k_amber, deg)
            E.SubElement(angles_el, 'Angle', class1=cls(a), class2=cls(b), class3=cls(c),
                         angle=f'{math.radians(deg):.10f}', k=f'{k_amber * 8.368:.6f}')

    if bundle['DIHE'] or bundle.get('IMPROPER'):
        dihe_el = root.find('PeriodicTorsionForce')
        if dihe_el is None:
            dihe_el = E.SubElement(root, 'PeriodicTorsionForce', ordering='amber')
        grouped = {}
        quads = {}
        finished = set()
        for quad, idivf, pk, phase_deg, pn in bundle['DIHE']:
            canon = min(quad, tuple(reversed(quad)))
            term = (abs(int(round(pn))), math.radians(phase_deg), (pk / idivf) * 4.184)
            if canon in finished or canon not in grouped:
                grouped[canon] = [term]
                quads[canon] = quad
                finished.discard(canon)
            else:
                grouped[canon].append(term)
            if pn >= 0:
                finished.add(canon)
        for canon, terms in grouped.items():
            a, b, c, d = quads[canon]
            attrs = {'class1': cls(a), 'class2': cls(b), 'class3': cls(c), 'class4': cls(d)}
            for idx, (per, phase_rad, k_kj) in enumerate(terms, 1):
                attrs[f'periodicity{idx}'] = str(per)
                attrs[f'phase{idx}'] = f'{phase_rad:.10f}'
                attrs[f'k{idx}'] = f'{k_kj:.10f}'
            E.SubElement(dihe_el, 'Proper', **attrs)
        seen_impropers = set()
        for (a, b, c, d), pk, phase_deg, pn in bundle.get('IMPROPER', ()):
            per = abs(int(round(pn)))
            imp_key = ((a, b, c, d), round(pk, 8), round(phase_deg, 8), per)
            if imp_key in seen_impropers:
                continue
            seen_impropers.add(imp_key)
            # Amber IMPROPER places the central atom at position 3 (c); OpenMM places it at class1.
            E.SubElement(
                dihe_el, 'Improper',
                class1=cls(c), class2=cls(a), class3=cls(b), class4=cls(d),
                periodicity1=str(per),
                phase1=f'{math.radians(phase_deg):.10f}',
                k1=f'{pk * 4.184:.10f}',
            )

    if bundle['NONB']:
        nb_native = native.find('NonbondedForce')
        nb_el = root.find('NonbondedForce')
        if include_nonbonded and nb_el is None:
            nb_el = E.SubElement(root, 'NonbondedForce', **nb_native.attrib)
            if any(a.tag == 'UseAttributeFromResidue' for a in nb_native):
                E.SubElement(nb_el, 'UseAttributeFromResidue', name='charge')
        seen_nonb = {}
        for name, rmin, eps in bundle['NONB']:
            if name in seen_nonb:
                prev_rmin, prev_eps = seen_nonb[name]
                if abs(prev_rmin - rmin) > 1e-6 or abs(prev_eps - eps) > 1e-6:
                    raise ValueError(f'Conflicting NONB entry for atom type {name!r} across frcmod files')
                continue
            seen_nonb[name] = (rmin, eps)
            sigma = rmin * 2.0 * (2.0 ** (-1.0 / 6.0)) * 0.1
            epsilon = eps * 4.184
            tname = type_prefix + name
            nb_row = E.Element('Atom', type=tname, sigma=f'{sigma:.16g}', epsilon=f'{epsilon:.16g}')
            extra_nb[tname] = nb_row
            if include_nonbonded:
                if class_prefix:
                    E.SubElement(nb_el, 'Atom', **{'class': class_prefix + name},
                                 sigma=f'{sigma:.16g}', epsilon=f'{epsilon:.16g}')
                else:
                    nb_el.append(nb_row)
    return extra_types, extra_nb


def custom_xml(folder, force_field, names=None, *, data_dir=None, mode=None, extra_folder=None, mixed_folder=None, template_sources=None):
    from .catalog import by_name
    from .off import read_units
    from .topology import _REUSED_MAPS

    resolved_mode = infer_mode_from_library(folder) if mode is None else mode
    other_mode = 'anionize' if resolved_mode == 'cationize' else 'cationize'
    folders = {resolved_mode: Path(folder)}
    if extra_folder is not None:
        folders[other_mode] = Path(extra_folder)
    if mixed_folder is not None:
        folders['mixed'] = Path(mixed_folder)
    xml_path = Path(data_dir or data_directory()) / profile(force_field)['xml']
    stamp = os.stat(xml_path)
    native = _parsed_native_xml(os.fspath(xml_path), stamp.st_mtime_ns, stamp.st_size)
    types = {t.get('name'): t for t in native.find('AtomTypes')}
    templates = {r.get('name'): {a.get('name'): a.get('type') for a in r.findall('Atom')}
                 for r in native.find('Residues')}
    nb = native.find('NonbondedForce')
    per_residue_charge = any(a.tag == 'UseAttributeFromResidue' and a.get('name') == 'charge' for a in nb)
    root = E.Element('ForceField')
    custom_types = E.SubElement(root, 'AtomTypes')
    bundle = {'MASS': [], 'BOND': [], 'ANGLE': [], 'DIHE': [], 'IMPROPER': [], 'NONB': []}
    seen_folders = set()
    for path in folders.values():
        resolved_path = path.resolve()
        if resolved_path in seen_folders:
            continue
        seen_folders.add(resolved_path)
        part = load_frcmod_bundle(resolved_path)
        for key in bundle:
            bundle[key].extend(part[key])
    extra_types, extra_nb = append_frcmod_xml(root, bundle, native, include_nonbonded=per_residue_charge)
    types.update(extra_types)
    residues = E.SubElement(root, 'Residues')
    output_nb = None
    if not per_residue_charge:
        output_nb = E.SubElement(root, 'NonbondedForce', **nb.attrib)

    def normalized(value):
        return value.removeprefix('protein-')

    def basic_type(amber_type, atomic_number):
        aliases = {'2C': 'CT', '3C': 'CT', 'CX': 'CT', 'C8': 'CT', 'CO': 'C'}
        symbols = {1: 'H', 6: 'C', 7: 'N', 8: 'O', 9: 'F', 15: 'P', 16: 'S', 17: 'Cl', 35: 'Br', 53: 'I'}
        symbol = symbols.get(atomic_number)
        if symbol is None:
            raise ValueError(f'{force_field}: unsupported atomic number {atomic_number} for {amber_type}')
        for wanted in (amber_type, aliases.get(amber_type, amber_type)):
            matches = [name for name, row in types.items()
                       if normalized(row.get('class', '')) == wanted
                       and row.get('element') == symbol]
            preferred = 'protein-' + wanted
            if preferred in matches:
                return preferred
            if matches:
                return matches[0]
        raise ValueError(f'{force_field}: no supported protein type for {amber_type}')

    def nonbonded(type_name):
        if type_name in extra_nb:
            return extra_nb[type_name]
        cls = types[type_name].get('class')
        for row in nb:
            if row.tag == 'Atom' and (row.get('type') == type_name or row.get('class') == cls):
                return row
        raise ValueError('Missing native nonbonded definition for ' + type_name)

    def _emit_template(owner_mode, name, library):
        type_prefix = 'mixed' if owner_mode == 'mixed' else mode_spec(owner_mode).type_prefix
        spec = by_name(name, mode=owner_mode)
        source_name = ('N' if spec['context'] == 'n_terminal' else 'C' if spec['context'] == 'c_terminal' else '') + spec['parent']
        cym_fallback = source_name not in templates and spec['parent'] == 'CYM'
        if cym_fallback:
            source_name = ('N' if spec['context'] == 'n_terminal' else 'C' if spec['context'] == 'c_terminal' else '') + 'CYS'
        if source_name not in templates:
            raise ValueError(f'{force_field}: native parent template {source_name} is unavailable')
        parent = templates[source_name]
        mapping = _REUSED_MAPS.get(spec.get('reused_from'), {}) if owner_mode == 'cationize' else {}
        inverse = {new: old for old, new in mapping.items()}
        unit = read_units(library)[name]
        residue = E.SubElement(residues, 'Residue', name=name)
        if owner_mode == 'mixed':
            changed = set()
            if spec.get('side_mode') == 'anionize':
                changed |= {'NZ', 'CB', 'CG', 'CD', 'CE'}
            elif spec.get('side_mode') == 'cationize':
                changed |= {'CG', 'CD', 'OD1', 'OE1'}
            if spec.get('terminal_mode') == 'anionize':
                changed |= {'N'}
            elif spec.get('terminal_mode') == 'cationize':
                changed |= {'O'}
        elif owner_mode == 'anionize':
            changed = (
                ({'NZ', 'CB', 'CG', 'CD', 'CE'} if 'side' in spec['modified_groups'] else set())
                | ({'N'} if 'terminal' in spec['modified_groups'] else set())
                | ({'CB', 'SG'} if cym_fallback else set())
            )
        else:
            changed = (
                ({'CG', 'CD', 'OD1', 'OE1'} if 'side' in spec['modified_groups'] else set())
                | ({'O'} if 'terminal' in spec['modified_groups'] else set())
                | ({'CB', 'SG'} if cym_fallback else set())
            )
        for atom in unit['atoms']:
            role = inverse.get(atom['name'], atom['name'])
            type_name = parent.get(role) if atom['atomic_number'] != 1 and role not in changed else None
            type_name = type_name or basic_type(atom['amber_type'], atom['atomic_number'])
            if not per_residue_charge:
                unique = f'{type_prefix}-{name}-{atom["name"]}'
                attributes = dict(types[type_name].attrib)
                attributes['name'] = unique
                E.SubElement(custom_types, 'Type', **attributes)
                parameters = nonbonded(type_name)
                E.SubElement(output_nb, 'Atom', type=unique, charge=str(atom['initial_template_charge_e']),
                             sigma=parameters.get('sigma'), epsilon=parameters.get('epsilon'))
                type_name = unique
            E.SubElement(residue, 'Atom', name=atom['name'], type=type_name,
                         charge=str(atom['initial_template_charge_e']))
        for i, j in unit['bonds']:
            E.SubElement(residue, 'Bond', atomName1=unit['atoms'][i]['name'], atomName2=unit['atoms'][j]['name'])
        if spec['context'] != 'n_terminal':
            E.SubElement(residue, 'ExternalBond', atomName=mapping.get('N', 'N'))
        if spec['context'] != 'c_terminal':
            E.SubElement(residue, 'ExternalBond', atomName=mapping.get('C', 'C'))
        if spec['parent'] == 'CYX':
            E.SubElement(residue, 'ExternalBond', atomName='SG')

    if template_sources is not None:
        seen_names = set()
        for owner_mode, name in template_sources:
            if name in seen_names:
                raise ValueError(f'Duplicate template name in ForceField XML: {name}')
            seen_names.add(name)
            if owner_mode not in folders:
                raise ValueError(f'Missing parameter directory for {owner_mode} template {name}')
            library = folders[owner_mode] / f'{name}.lib'
            if not library.is_file():
                raise ValueError(f'Requested custom template {name} ({owner_mode}) is unavailable')
            _emit_template(owner_mode, name, library)
        return E.tostring(root, encoding='unicode')

    found = []
    for library in sorted(Path(folder).glob('*.lib')):
        name = library.stem
        if names is not None and name not in names:
            continue
        _emit_template(resolved_mode, name, library)
        found.append(name)
    if names is not None and set(found) != set(names):
        raise ValueError('One or more requested custom templates are unavailable')
    return E.tostring(root, encoding='unicode')


def check_bonded_coverage(system, topology):
    """Fail when a bond or angle of the topology has no force-field term."""
    bonds = sum(f.getNumBonds() for f in system.getForces() if type(f).__name__ == 'HarmonicBondForce')
    angles = sum(f.getNumAngles() for f in system.getForces() if type(f).__name__ == 'HarmonicAngleForce')
    degree = {}
    edges = list(topology.bonds())
    for first, second in edges:
        degree[first.index] = degree.get(first.index, 0) + 1
        degree[second.index] = degree.get(second.index, 0) + 1
    expected_angles = sum(d * (d - 1) // 2 for d in degree.values())
    if bonds != len(edges) or angles != expected_angles:
        raise ValueError(f'Force field lacks parameters: {bonds}/{len(edges)} bond and '
                         f'{angles}/{expected_angles} angle terms; check the atom types of the residue templates')


@lru_cache(maxsize=64)
def _cached_forcefield(folder_str, extra_folder_str, mixed_folder_str, force_field, implicit, names_key, sources_key, stamp, mode):
    """Build and cache OpenMM ForceField objects across repeated steps."""
    import io
    from openmm.app import ForceField

    del stamp
    names = None if names_key is None else list(names_key)
    sources = None if sources_key is None else list(sources_key)
    if force_field == 'ff14SB':
        from .openmm_backend import template_xml
        files = ['amber14/protein.ff14SB.xml']
        if implicit:
            files.append('implicit/gbn2.xml')
        return ForceField(
            *files,
            io.StringIO(template_xml(
                folder_str, names, mode=mode,
                extra_folder=extra_folder_str, mixed_folder=mixed_folder_str,
                template_sources=sources,
            )),
        )
    files = [profile(force_field)['xml']]
    if implicit:
        files.append('implicit/gbn2.xml')
    return ForceField(
        *files,
        io.StringIO(custom_xml(
            folder_str, force_field, names, mode=mode,
            extra_folder=extra_folder_str, mixed_folder=mixed_folder_str,
            template_sources=sources,
        )),
    )


def load_forcefield(folder, force_field='ff14SB', implicit=False, names=None, *,
                    mode=None, extra_folder=None, mixed_folder=None, template_sources=None):
    """Return a cached OpenMM ForceField invalidated if any loaded library file changes."""
    profile(force_field)
    folder_path = Path(folder).resolve()
    resolved_mode = infer_mode_from_library(folder_path) if mode is None else mode
    other_mode = 'anionize' if resolved_mode == 'cationize' else 'cationize'
    extra_path = Path(extra_folder).resolve() if extra_folder is not None else None
    mixed_path = Path(mixed_folder).resolve() if mixed_folder is not None else None
    folders = {resolved_mode: folder_path}
    if extra_path is not None:
        folders[other_mode] = extra_path
    if mixed_path is not None:
        folders['mixed'] = mixed_path
    sources_key = None if template_sources is None else tuple(sorted(set(template_sources)))
    names_key = None if (names is None or sources_key is not None) else tuple(sorted(set(names)))
    if sources_key is not None:
        lib_paths = [folders[owner] / f'{name}.lib' for owner, name in sources_key if owner in folders]
    elif names_key is None:
        lib_paths = sorted(folder_path.glob('*.lib'))
    else:
        lib_paths = [folder_path / f'{name}.lib' for name in names_key]
    for path in dict.fromkeys(folders.values()):
        lib_paths.extend(sorted(path.glob('*.frcmod')))
    stamp_items = []
    for p in lib_paths:
        try:
            st = p.stat()
        except OSError:
            stamp_items.append((str(p), None, None))
        else:
            if stat.S_ISREG(st.st_mode):
                stamp_items.append((str(p), st.st_mtime_ns, st.st_size))
            else:
                stamp_items.append((str(p), None, None))
    stamp = tuple(stamp_items)
    return _cached_forcefield(
        os.fspath(folder_path),
        os.fspath(extra_path) if extra_path is not None else None,
        os.fspath(mixed_path) if mixed_path is not None else None,
        force_field,
        bool(implicit),
        names_key,
        sources_key,
        stamp,
        resolved_mode,
    )
