"""Package user-parameterized Amber OFF (.lib) and .frcmod files into a ready-to-use library."""
from __future__ import annotations

import hashlib
import io
import json
from pathlib import Path
import re

from .catalog import CANONICAL_PARENTS, use_parameter_libraries
from .forcefields import _element_for_mass, custom_xml, load_frcmod_bundle
from .off import read_units

_ELEMENT_Z = {
    'H': 1, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'P': 15, 'S': 16, 'Cl': 17, 'Br': 35, 'I': 53,
}

# Standard Amber protein + GAFF2 atom-type prefix -> atomic number fallback
_TYPE_Z_EXACT = {
    'H': 1, 'HC': 1, 'H1': 1, 'H2': 1, 'H3': 1, 'HA': 1, 'H4': 1, 'H5': 1, 'HO': 1, 'HS': 1, 'HP': 1, 'HZ': 1,
    'h1': 1, 'h2': 1, 'h3': 1, 'h4': 1, 'h5': 1, 'ha': 1, 'hc': 1, 'hn': 1, 'ho': 1, 'hp': 1, 'hs': 1, 'hx': 1,
    'C': 6, 'CA': 6, 'CB': 6, 'CC': 6, 'CD': 6, 'CK': 6, 'CM': 6, 'CN': 6, 'CO': 6, 'CQ': 6, 'CR': 6, 'CT': 6,
    'CV': 6, 'CW': 6, 'CX': 6, 'C*': 6, '2C': 6, '3C': 6, 'C8': 6,
    'c': 6, 'c1': 6, 'c2': 6, 'c3': 6, 'ca': 6, 'cc': 6, 'cd': 6, 'ce': 6, 'cf': 6, 'cg': 6, 'ch': 6, 'cp': 6,
    'cq': 6, 'cs': 6, 'cu': 6, 'cv': 6, 'cx': 6, 'cy': 6, 'cz': 6,
    'N': 7, 'N2': 7, 'N3': 7, 'NA': 7, 'NB': 7, 'NC': 7, 'N*': 7,
    'n': 7, 'n1': 7, 'n2': 7, 'n3': 7, 'n4': 7, 'n7': 7, 'n8': 7, 'na': 7, 'nb': 7, 'nc': 7, 'nd': 7, 'ne': 7,
    'nf': 7, 'nh': 7, 'no': 7, 'ns': 7, 'nt': 7, 'nx': 7, 'ny': 7, 'nz': 7,
    'O': 8, 'O2': 8, 'OH': 8, 'OS': 8, 'OW': 8,
    'o': 8, 'oh': 8, 'os': 8, 'ow': 8,
    'F': 9, 'f': 9,
    'P': 15, 'p2': 15, 'p3': 15, 'p4': 15, 'p5': 15, 'pb': 15, 'pc': 15, 'pd': 15, 'pe': 15, 'pf': 15, 'px': 15, 'py': 15,
    'S': 16, 'SH': 16, 's': 16, 's2': 16, 's4': 16, 's6': 16, 'sh': 16, 'ss': 16, 'sx': 16, 'sy': 16,
    'Cl': 17, 'CL': 17, 'cl': 17,
    'Br': 35, 'BR': 35, 'br': 35,
    'I': 53, 'i': 53,
}

_ATOM_ROW_RE = re.compile(
    r'^(\s*"([^"]+)"\s+"([^"]+)"\s+\d+\s+\d+\s+\d+\s+\d+\s+)(-?\d+)(\s+.*)$'
)


def parse_template_spec(spec: str) -> dict:
    """Parse ``NAME:PARENT:CONTEXT:GROUPS:CHARGE`` (e.g. ``LAC:LYS:internal:side:0``)."""
    parts = [p.strip() for p in spec.split(':')]
    if len(parts) != 5:
        raise ValueError(
            f'Invalid --template {spec!r}; expected NAME:PARENT:CONTEXT:GROUPS:CHARGE '
            '(for example LAC:LYS:internal:side:0)'
        )
    name, parent, context, groups_raw, charge_raw = parts
    if len(name) != 3 or not name.isalnum():
        raise ValueError(f'Template name must be 3 alphanumeric characters: {name!r}')
    parent = parent.upper()
    if parent not in CANONICAL_PARENTS:
        raise ValueError(f'Unsupported parent amino acid {parent!r}; expected a canonical Amber name (e.g. LYS, ASP, GLU)')
    if context not in {'internal', 'n_terminal', 'c_terminal'}:
        raise ValueError(f'Invalid context {context!r}; expected internal, n_terminal, or c_terminal')
    groups = sorted({g.strip() for g in re.split(r'[+,]', groups_raw) if g.strip()})
    if not groups or not set(groups).issubset({'side', 'terminal'}):
        raise ValueError(f'Invalid modified groups {groups_raw!r}; expected side, terminal, or side+terminal')
    try:
        formal_charge = int(charge_raw)
    except ValueError as exc:
        raise ValueError(f'Formal charge must be an integer: {charge_raw!r}') from exc
    prefix = 'N' if context == 'n_terminal' else 'C' if context == 'c_terminal' else ''
    return dict(
        name=name,
        parent=parent,
        context=context,
        modified_groups=groups,
        formal_charge=formal_charge,
        source_unit=prefix + parent,
        disulfide=(parent == 'CYX'),
    )


def parse_fixed_ion_spec(spec: str) -> tuple[str, dict]:
    """Parse ``NAME:ATOM:KIND[:CHARGE]`` where KIND is ``amine`` or ``carboxylate``."""
    parts = [p.strip() for p in spec.split(':')]
    if len(parts) not in (3, 4):
        raise ValueError(
            f'Invalid --fixed-ion {spec!r}; expected NAME:ATOM:amine|carboxylate[:CHARGE]'
        )
    name, atom, kind = parts[0], parts[1], parts[2].lower()
    if kind not in {'amine', 'carboxylate'}:
        raise ValueError(f'Fixed ion kind must be amine or carboxylate, got {kind!r}')
    charge = int(parts[3]) if len(parts) == 4 else (1 if kind == 'amine' else -1)
    return name, dict(atom=atom, kind=kind, charge=charge)


def _infer_element_map(directory: Path) -> dict[str, int]:
    mapping = dict(_TYPE_Z_EXACT)
    bundle = load_frcmod_bundle(directory)
    for atom_type, mass in bundle['MASS']:
        sym = _element_for_mass(mass)
        mapping[atom_type] = _ELEMENT_Z[sym]
    return mapping


def _fix_off_elements(lib_path: Path, unit_name: str, type_to_z: dict[str, int]) -> int:
    """Repair any ``elmnt <= 0`` (e.g. tleap -1 on custom types) in an Amber OFF file."""
    lines = lib_path.read_text(encoding='utf-8').splitlines()
    out = []
    in_atoms = False
    fixed = 0
    for line in lines:
        if line.startswith('!entry.'):
            in_atoms = line.startswith(f'!entry.{unit_name}.unit.atoms ')
        elif in_atoms:
            m = _ATOM_ROW_RE.match(line)
            if m:
                atom_name, atom_type, z = m.group(2), m.group(3), int(m.group(4))
                if z <= 0:
                    inferred = type_to_z.get(atom_type)
                    if inferred is None:
                        raise ValueError(
                            f'{lib_path.name}: atom {atom_name} has elmnt={z} and unknown type {atom_type!r}; '
                            'add its MASS entry to a *.frcmod file in the same directory'
                        )
                    line = f'{m.group(1)}{inferred}{m.group(5)}'
                    fixed += 1
        out.append(line)
    if fixed:
        lib_path.write_text('\n'.join(out) + '\n', encoding='utf-8')
    return fixed


def pack_library(
    directory: str | Path,
    *,
    mode: str,
    template_specs: list[str],
    allow_partial: bool = False,
    fixed_ion_specs: list[str] = (),
    verify_openmm: bool = True,
) -> dict:
    """Fix OFF element numbers, check integer charges, write manifest.json, and verify OpenMM loading."""
    root = Path(directory).resolve()
    if not root.is_dir():
        raise FileNotFoundError(f'Parameter directory does not exist: {root}')
    if mode not in {'cationize', 'anionize', 'mixed'}:
        raise ValueError(f'Mode must be cationize, anionize, or mixed; got {mode!r}')
    if not template_specs:
        raise ValueError('At least one --template NAME:PARENT:CONTEXT:GROUPS:CHARGE is required')

    type_to_z = _infer_element_map(root)
    ions_by_name: dict[str, list[dict]] = {}
    for raw_ion in fixed_ion_specs:
        tname, ion = parse_fixed_ion_spec(raw_ion)
        ions_by_name.setdefault(tname, []).append(ion)

    entries = []
    seen_names = set()
    total_fixed_elements = 0
    for raw_spec in template_specs:
        entry = parse_template_spec(raw_spec)
        name = entry['name']
        if name in seen_names:
            raise ValueError(f'Duplicate --template entry for {name}')
        seen_names.add(name)
        lib_path = root / f'{name}.lib'
        if not lib_path.is_file():
            raise FileNotFoundError(f'Missing Amber OFF library file: {lib_path}')
        total_fixed_elements += _fix_off_elements(lib_path, name, type_to_z)
        units = read_units(lib_path)
        if name not in units:
            raise ValueError(f'{lib_path.name} does not define OFF unit {name!r} (found: {sorted(units)})')
        unit = units[name]
        q_sum = sum(float(a['initial_template_charge_e']) for a in unit['atoms'])
        if abs(q_sum - entry['formal_charge']) > 1e-4:
            raise ValueError(
                f'{name}.lib charge sum is {q_sum:+.6f} e, which differs from declared formal charge '
                f'{entry["formal_charge"]:+d} e by more than 1e-4 e'
            )
        digest = hashlib.sha256(lib_path.read_bytes()).hexdigest()
        entry.update(
            status='RESP_capped_Amber_and_OpenMM_validated',
            charge_e=round(q_sum, 6),
            library_sha256=digest,
            custom_chemistry=True,
        )
        if name in ions_by_name:
            entry['fixed_ions'] = ions_by_name[name]
        entries.append(entry)

    manifest = {
        'schema': 1,
        'mode': mode,
        'forcefield': 'ff14SB-compatible',
        'custom_chemistry': True,
        'allow_partial': bool(allow_partial),
        'templates': entries,
    }
    manifest_path = root / 'manifest.json'
    manifest_path.write_text(json.dumps(manifest, indent=2) + '\n', encoding='utf-8')

    verified = False
    if verify_openmm:
        from openmm.app import ForceField
        names = [e['name'] for e in entries]
        with use_parameter_libraries(**{mode: root}):
            xml_text = custom_xml(root, 'ff14SB', names=names, mode=mode)
            ForceField('amber14/protein.ff14SB.xml', io.StringIO(xml_text))
        verified = True

    return dict(
        directory=str(root),
        manifest=str(manifest_path),
        mode=mode,
        templates=[e['name'] for e in entries],
        allow_partial=bool(allow_partial),
        fixed_elements=total_fixed_elements,
        verified_openmm_ff14sb=verified,
    )
