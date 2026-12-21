"""Conservative PROPKA diagnostics for cationized (+1 ammonium) and anionized (-1 carboxylate) products."""
from __future__ import annotations

import contextlib
import hashlib
import importlib.metadata
import io
import json
import logging
import math
from pathlib import Path
import string

from .catalog import is_builtin_template, templates

_STANDARD_NATIVE_HEAVY = frozenset({
    'N', 'CA', 'C', 'O', 'OXT',
    'CB', 'CG', 'CG1', 'CG2', 'CD', 'CD1', 'CD2', 'CE', 'CE1', 'CE2', 'CE3',
    'CZ', 'CZ2', 'CZ3', 'CH2', 'ND1', 'ND2', 'NE', 'NE1', 'NE2', 'NH1', 'NH2',
    'NZ', 'OD1', 'OD2', 'OE1', 'OE2', 'OG', 'OG1', 'OH', 'SD', 'SG',
})
from .modes import normalize_mode


class ProtonationError(ValueError):
    """Chemistry, mapping or model controls could not be audited safely."""


_ALIASES = {'HID': 'HIS', 'HIE': 'HIS', 'HIP': 'HIS', 'CYX': 'CYS', 'CYM': 'CYS',
            'ASH': 'ASP', 'GLH': 'GLU', 'LYN': 'LYS', 'TYM': 'TYR'}
_HISTIDINES = frozenset(('HID', 'HIE', 'HIP'))


def _json(path, record):
    Path(path).write_text(json.dumps(record, separators=(',', ':'), allow_nan=False) + '\n')


def _resolve_mode(structure, mode):
    if mode is not None:
        return normalize_mode(mode)
    if hasattr(structure, 'mode'):
        return normalize_mode(structure.mode)
    return 'cationize'


def _topology(structure, mode):
    if hasattr(structure, 'peptide_bonds') and hasattr(structure, 'chains'):
        return structure
    from .topology import inspect_structure
    return inspect_structure(structure, mode=mode)


def prepare_input(structure, *, mode=None):
    """Return (heavy-PDB text, exact ordinal/atom/graph mapping) without writes."""
    resolved_mode = _resolve_mode(structure, mode)
    info = _topology(structure, resolved_mode)
    heavy_count = sum(1 for a in info.atoms if a.atomic_number != 1)
    if len(info.residues) > 9999 or heavy_count > 99999:
        raise ProtonationError('PROPKA PDB index limits exceeded; split input only with a reviewed electrostatic policy')
    if len(info.chains) > 62:
        raise ProtonationError('PROPKA supports at most 62 distinct mapped PDB chain identifiers here')
    chain_ids = string.ascii_uppercase + string.ascii_lowercase + string.digits
    atoms = {a.index: a for a in info.atoms}
    graph = {i: set() for i in atoms}
    for a, b in info.bonds:
        graph[a].add(b)
        graph[b].add(a)
    lines, mapping, expected, introduced_amines, introduced_carboxylates, nterms, heavy_keys, atom_mapping = [], [], [], [], [], [], {}, []
    chain_ends = {chain[-1] for chain in info.chains}
    known_by_mode = {
        m: {s['name']: s for s in templates(m)}
        for m in ('cationize', 'anionize', 'mixed')
    }
    for r in info.residues:
        res_mode = r.source_mode or (resolved_mode if r.modified_groups else None)
        spec = known_by_mode[res_mode].get(r.canonical_name) if res_mode else None
        if r.modified_groups and spec is None:
            raise ProtonationError(f'Unknown modified template at residue ordinal {r.ordinal}: {r.canonical_name}')
        row = dict(
            residue_ordinal=r.ordinal, chain_id=r.chain_id, chain_ordinal=r.chain_ordinal,
            original_id=r.original_id, source_state=r.canonical_name,
            native_state=r.parent if r.modified_groups else r.canonical_name,
            context=r.context, modified_groups=list(r.modified_groups), modified_residue=bool(r.modified_groups),
            source_mode=res_mode,
            mapped_chain_id=chain_ids[r.chain_ordinal - 1],
        )
        mapping.append(row)
        native_inverse = {actual: native for native, actual in r.native_atom_names.items()}
        backbone = {r.native_atom_indices[n] for n in ('N', 'CA', 'C', 'O', 'OXT') if n in r.native_atom_indices}
        introduced = {}
        added_names = set()
        is_custom_chem = bool(
            spec and (spec.get('custom_chemistry') or not is_builtin_template(r.canonical_name, res_mode))
        )
        if is_custom_chem and r.modified_groups:
            explicit_added = spec.get('added_atoms')
            if explicit_added is not None:
                added_names = {str(n).strip() for n in explicit_added}
            else:
                added_names = {
                    atoms[i].name for i in r.atom_indices
                    if atoms[i].atomic_number != 1 and atoms[i].name not in _STANDARD_NATIVE_HEAVY
                }
            for ion in spec.get('fixed_ions', ()):
                ion_atom = str(ion.get('atom', '')).strip()
                ion_kind = str(ion.get('kind', '')).strip().lower()
                ion_group = str(ion.get('group', r.modified_groups[0])).strip()
                matching = [i for i in r.atom_indices if atoms[i].name == ion_atom]
                if len(matching) != 1:
                    raise ProtonationError(
                        f'Custom fixed ion atom {ion_atom!r} is missing/ambiguous at residue ordinal {r.ordinal}'
                    )
                idx_ion = matching[0]
                if idx_ion in introduced:
                    raise ProtonationError(
                        f'Duplicate custom fixed ion atom {ion_atom!r} at residue ordinal {r.ordinal}'
                    )
                if ion_kind == 'amine':
                    ion_entry = dict(
                        residue_ordinal=r.ordinal, atom=ion_atom, modified_group=ion_group,
                        fixed_charge_e=int(ion.get('charge', 1)), chain_id=r.chain_id, original_id=r.original_id,
                    )
                    introduced[idx_ion] = ('cationize', ion_group, ion_entry)
                    introduced_amines.append(ion_entry)
                elif ion_kind == 'carboxylate':
                    ion_entry = dict(
                        residue_ordinal=r.ordinal, atom=ion_atom, modified_group=ion_group,
                        fixed_charge_e=int(ion.get('charge', -1)), chain_id=r.chain_id, original_id=r.original_id,
                    )
                    introduced[idx_ion] = ('anionize', ion_group, ion_entry)
                    introduced_carboxylates.append(ion_entry)
                else:
                    raise ProtonationError(
                        f'Unsupported custom fixed ion kind {ion_kind!r} at residue ordinal {r.ordinal}'
                    )
        elif res_mode == 'cationize' and r.modified_groups:
            reused_fragments = {
                'ASL': {'N2', 'C5', 'C6', 'N3'}, 'NSL': {'N2', 'C5', 'C6', 'N3'},
                'GLS': {'N2', 'C6', 'C7', 'N3'}, 'LCL': {'N2', 'C3', 'C4', 'N3'},
            }
            added_names = reused_fragments.get(spec.get('reused_from'), set()) if spec else set()
            if spec and not spec.get('reused_from'):
                added_names = {f'{prefix}{i}' for group in r.modified_groups
                               for prefix in ('S' if group == 'side' else 'T',) for i in range(1, 5)}
            for group in r.modified_groups:
                name = 'N3' if spec and spec.get('reused_from') else ('S4' if group == 'side' else 'T4')
                matching = [i for i in r.atom_indices if atoms[i].name == name]
                if len(matching) != 1 or atoms[matching[0]].atomic_number != 7:
                    raise ProtonationError(f'Added {group} ammonium nitrogen is missing/ambiguous at residue ordinal {r.ordinal}: {name}')
                i = matching[0]
                hydrogen_neighbors = [j for j in graph[i] if atoms[j].atomic_number == 1]
                heavy_neighbors = [j for j in graph[i] if atoms[j].atomic_number != 1]
                if len(hydrogen_neighbors) != 3 or len(heavy_neighbors) != 1 or atoms[heavy_neighbors[0]].atomic_number != 6:
                    raise ProtonationError(f'Added amine {r.ordinal}:{name} must retain one carbon bond and three hydrogens (+1 ammonium invariant)')
                ion_entry = dict(residue_ordinal=r.ordinal, atom=name, modified_group=group,
                                 fixed_charge_e=1, chain_id=r.chain_id, original_id=r.original_id)
                introduced[i] = ('cationize', group, ion_entry)
                introduced_amines.append(ion_entry)
        elif res_mode == 'anionize' and r.modified_groups:
            added_names = {f'{prefix}{i}' for group in r.modified_groups
                           for prefix in ('S' if group == 'side' else 'T',) for i in range(1, 8)}
            for group in r.modified_groups:
                name = 'S5' if group == 'side' else 'T5'
                matching = [i for i in r.atom_indices if atoms[i].name == name]
                if len(matching) != 1 or atoms[matching[0]].atomic_number != 6:
                    raise ProtonationError(f'Added {group} carboxylate carbon is missing/ambiguous at residue ordinal {r.ordinal}: {name}')
                i = matching[0]
                hydrogen_neighbors = [j for j in graph[i] if atoms[j].atomic_number == 1]
                oxygens = [j for j in graph[i] if atoms[j].atomic_number == 8]
                carbons = [j for j in graph[i] if atoms[j].atomic_number == 6]
                if hydrogen_neighbors or len(oxygens) != 2 or len(carbons) != 1 or any(len(graph[o]) != 1 for o in oxygens):
                    raise ProtonationError(f'Added carboxylate {r.ordinal}:{name} must have one carbon, two terminal oxygens and no hydrogen (-1 invariant)')
                ion_entry = dict(residue_ordinal=r.ordinal, atom=name, modified_group=group,
                                 fixed_charge_e=-1, chain_id=r.chain_id, original_id=r.original_id)
                introduced[i] = ('anionize', group, ion_entry)
                introduced_carboxylates.append(ion_entry)

        elif res_mode == 'mixed' and r.modified_groups:
            side_mode = spec.get('side_mode')
            term_mode = spec.get('terminal_mode')
            added_names = set()
            for group, gmode in (('side', side_mode), ('terminal', term_mode)):
                prefix = 'S' if group == 'side' else 'T'
                if gmode == 'cationize':
                    added_names |= {f'{prefix}{i}' for i in range(1, 5)}
                    name = f'{prefix}4'
                    matching = [i for i in r.atom_indices if atoms[i].name == name]
                    if len(matching) != 1 or atoms[matching[0]].atomic_number != 7:
                        raise ProtonationError(f'Added {group} ammonium nitrogen is missing/ambiguous at residue ordinal {r.ordinal}: {name}')
                    i = matching[0]
                    hydrogen_neighbors = [j for j in graph[i] if atoms[j].atomic_number == 1]
                    heavy_neighbors = [j for j in graph[i] if atoms[j].atomic_number != 1]
                    if len(hydrogen_neighbors) != 3 or len(heavy_neighbors) != 1 or atoms[heavy_neighbors[0]].atomic_number != 6:
                        raise ProtonationError(f'Added amine {r.ordinal}:{name} must retain one carbon bond and three hydrogens (+1 ammonium invariant)')
                    ion_entry = dict(residue_ordinal=r.ordinal, atom=name, modified_group=group,
                                     fixed_charge_e=1, chain_id=r.chain_id, original_id=r.original_id)
                    introduced[i] = ('cationize', group, ion_entry)
                    introduced_amines.append(ion_entry)
                elif gmode == 'anionize':
                    added_names |= {f'{prefix}{i}' for i in range(1, 8)}
                    name = f'{prefix}5'
                    matching = [i for i in r.atom_indices if atoms[i].name == name]
                    if len(matching) != 1 or atoms[matching[0]].atomic_number != 6:
                        raise ProtonationError(f'Added {group} carboxylate carbon is missing/ambiguous at residue ordinal {r.ordinal}: {name}')
                    i = matching[0]
                    hydrogen_neighbors = [j for j in graph[i] if atoms[j].atomic_number == 1]
                    oxygens = [j for j in graph[i] if atoms[j].atomic_number == 8]
                    carbons = [j for j in graph[i] if atoms[j].atomic_number == 6]
                    if hydrogen_neighbors or len(oxygens) != 2 or len(carbons) != 1 or any(len(graph[o]) != 1 for o in oxygens):
                        raise ProtonationError(f'Added carboxylate {r.ordinal}:{name} must have one carbon, two terminal oxygens and no hydrogen (-1 invariant)')
                    ion_entry = dict(residue_ordinal=r.ordinal, atom=name, modified_group=group,
                                     fixed_charge_e=-1, chain_id=r.chain_id, original_id=r.original_id)
                    introduced[i] = ('anionize', group, ion_entry)
                    introduced_carboxylates.append(ion_entry)

        seen = set()
        for local_i, i in enumerate(r.atom_indices, 1):
            a = atoms[i]
            if a.atomic_number == 1:
                continue
            original_name = a.name
            name = native_inverse.get(original_name, original_name)
            try:
                element = {6: 'C', 7: 'N', 8: 'O', 16: 'S', 15: 'P', 9: 'F', 17: 'CL', 35: 'BR', 53: 'I'}[a.atomic_number]
            except KeyError as exc:
                raise ProtonationError('Unsupported heavy element in PROPKA input') from exc
            if name.lstrip(string.digits)[:len(element)].upper() != element:
                if local_i > 999:
                    raise ProtonationError('Too many atoms in one residue for PROPKA name mapping')
                name = f'{element}{local_i:03d}'
            if name in seen or len(name) > 4:
                raise ProtonationError(f'Ambiguous/unrepresentable PROPKA atom name at residue {r.ordinal}: {name}')
            seen.add(name)
            atom_mapping.append(dict(residue_ordinal=r.ordinal, atom_index=i, source_atom=original_name, propka_atom=name, element=element))
            if i in introduced:
                introduced[i][2]['propka_atom'] = name
            if res_mode == 'mixed':
                acylated_nitrogen = spec.get('terminal_mode') == 'anionize' and i == r.native_atom_indices['N']
                native_atom = i in backbone and not acylated_nitrogen
            elif res_mode == 'anionize':
                acylated_nitrogen = 'terminal' in r.modified_groups and i == r.native_atom_indices['N']
                native_atom = ((i in backbone and not acylated_nitrogen)
                               or (original_name not in added_names and 'side' not in r.modified_groups and not acylated_nitrogen))
            else:
                native_atom = i in backbone or (original_name not in added_names and 'side' not in r.modified_groups)
            if i in introduced:
                native_atom = False
            record = 'ATOM  ' if native_atom else 'HETATM'
            resname = _ALIASES.get(r.parent, r.parent) if native_atom else r.canonical_name
            if native_atom and 'side' in r.modified_groups:
                resname = 'ALA'
            if r.context == 'n_terminal' and i == r.native_atom_indices['N']:
                if not ((res_mode == 'anionize' and 'terminal' in r.modified_groups)
                        or (res_mode == 'mixed' and spec.get('terminal_mode') == 'anionize')):
                    nterms.append(dict(residue_ordinal=r.ordinal, atom=name, source_atom=original_name, held=True))
            try:
                xyz = [float(x) for x in info.coordinates[i]]
                if len(xyz) != 3 or not all(math.isfinite(x) for x in xyz):
                    raise ValueError
            except (ValueError, KeyError, TypeError) as exc:
                raise ProtonationError('Finite coordinates and supported explicit heavy elements are required') from exc
            if any(x < -999.999 or x > 9999.999 for x in xyz):
                raise ProtonationError('Coordinates exceed fixed-column PDB limits')
            serial = len(lines) + 1
            name_field = (' ' + name.ljust(3)) if len(element) == 1 and len(name) < 4 else name.ljust(4)
            lines.append(f'{record}{serial:5d} {name_field} {resname:>3s} {row["mapped_chain_id"]}{r.ordinal:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}{1.:6.2f}{0.:6.2f}          {element:>2s}')
            heavy_keys[i] = (r.ordinal, name)
        if r.ordinal in chain_ends:
            lines.append('TER   ')
    for a, b in info.bonds:
        if a in heavy_keys and b in heavy_keys:
            expected.append(sorted([list(heavy_keys[a]), list(heavy_keys[b])]))
    text = '\n'.join(lines) + '\nEND\n'
    has_mixed = bool(introduced_amines and introduced_carboxylates)
    group_key = 'introduced_amines' if resolved_mode == 'cationize' else 'introduced_carboxylates'
    primary_rows = introduced_amines if resolved_mode == 'cationize' else introduced_carboxylates
    manifest = dict(
        mode=resolved_mode, residues=mapping, atom_mapping=atom_mapping,
        **{group_key: primary_rows}, native_n_termini=nterms,
        expected_heavy_bonds=sorted(expected), expected_heavy_atoms=sorted([list(v) for v in heavy_keys.values()]),
    )
    if introduced_amines and 'introduced_amines' not in manifest:
        manifest['introduced_amines'] = introduced_amines
    if introduced_carboxylates and 'introduced_carboxylates' not in manifest:
        manifest['introduced_carboxylates'] = introduced_carboxylates
    if has_mixed:
        manifest['has_mixed_modifications'] = True
    digest = dict(pdb=text, mapping=mapping, graph=manifest['expected_heavy_bonds'])
    manifest['structure_sha256'] = hashlib.sha256(json.dumps(digest, sort_keys=True).encode()).hexdigest()
    return text, manifest


def _describe_bonds(differences, mapping, coordinates, limit=8):
    residues = {r['residue_ordinal']: r for r in mapping['residues']}

    def label(atom):
        r = residues[atom[0]]
        return f"{r['source_state']} {r['chain_id']}:{r['original_id']} {atom[1]}"

    parts = []
    for kind in ('extra_bonds', 'missing_bonds'):
        for first, second in differences[kind]:
            distance = math.dist(coordinates[tuple(first)], coordinates[tuple(second)])
            parts.append(f"{kind.split('_')[0]}: {label(first)} - {label(second)} ({distance:.2f} A)")
    more = f' (+{len(parts) - limit} more)' if len(parts) > limit else ''
    return '; '.join(parts[:limit]) + more + '.'


def _propka_parameters(factory):
    parameters = factory()
    if not hasattr(parameters, '__annotations__'):
        parameters.__annotations__ = dict(factory.__annotations__)
    return parameters


def calculate(structure, output_dir, *, pH=7.4, fixed=False, mode=None):
    """Run the installed PROPKA Python API; fail on unrecognized introduced groups."""
    pH = float(pH)
    if not math.isfinite(pH):
        raise ValueError('pH must be finite')
    resolved_mode = _resolve_mode(structure, mode)
    try:
        from propka.input import read_parameter_file, read_molecule_file
        from propka.lib import loadOptions
        from propka.molecular_container import MolecularContainer
        from propka.parameters import Parameters
    except ImportError as exc:
        raise ImportError('Protonation checks require propka>=3.4,<4 in the project Python environment') from exc
    pdb, mapping = prepare_input(structure, mode=resolved_mode)
    info_atoms = {(int(l[22:26]), l[12:16].strip()): (float(l[30:38]), float(l[38:46]), float(l[46:54]))
                  for l in pdb.splitlines() if l.startswith(('ATOM  ', 'HETATM'))}
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=False)
    inp = out / 'input.pdb'
    inp.write_text(pdb)
    _json(out / 'mapping.json', mapping)
    logger = logging.getLogger('propka')
    handler = logging.FileHandler(out / 'propka.log', mode='w')
    old_level, old_propagate = logger.level, logger.propagate
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)
    logger.propagate = False
    is_cat = resolved_mode == 'cationize'
    group_key = 'introduced_amines' if is_cat else 'introduced_carboxylates'
    flag_key = 'introduced_amine' if is_cat else 'introduced_carboxylate'
    rec_key = 'recognized_added_amines' if is_cat else 'recognized_added_carboxylates'
    fix_key = 'fixed_added_amines' if is_cat else 'fixed_added_carboxylates'
    try:
        opts = loadOptions((str(inp), '--pH', str(pH)))
        parameters = read_parameter_file(opts.parameters, _propka_parameters(Parameters))
        with (out / 'stdout.txt').open('w') as stdout, contextlib.redirect_stdout(stdout):
            mol = read_molecule_file(str(inp), MolecularContainer(parameters, opts), stream=io.StringIO(pdb))
            if len(mol.conformation_names) != 1:
                raise ProtonationError('PROPKA input unexpectedly created multiple conformations')
            conf = mol.conformations[mol.conformation_names[0]]
            observed_atoms = sorted([[a.res_num, a.name] for a in conf.atoms if a.element != 'H'])
            if observed_atoms != mapping['expected_heavy_atoms']:
                raise ProtonationError('PROPKA atom mapping differs from the source topology')
            observed = set()
            for a in conf.atoms:
                if a.element == 'H':
                    continue
                for b in a.bonded_atoms:
                    if b.element != 'H':
                        observed.add(tuple(sorted(((a.res_num, a.name), (b.res_num, b.name)))))
            expected = {tuple(tuple(x) for x in pair) for pair in mapping['expected_heavy_bonds']}
            if observed != expected:
                differences = dict(missing_bonds=sorted(expected - observed), extra_bonds=sorted(observed - expected))
                _json(out / 'graph_mismatch.json', differences)
                raise ProtonationError(
                    f'PROPKA inferred heavy graph differs: {len(expected - observed)} missing and {len(observed - expected)} extra bonds. '
                    f'{_describe_bonds(differences, mapping, info_atoms)} '
                    'Fix the contacts or connectivity in the input structure.'
                )
            amines_set = {(a['residue_ordinal'], a['propka_atom']) for a in mapping.get('introduced_amines', [])}
            carboxylates_set = {(a['residue_ordinal'], a['propka_atom']) for a in mapping.get('introduced_carboxylates', [])}
            recognized_amines = {(g.atom.res_num, g.atom.name) for g in conf.groups
                                 if g.type == 'N31' and (g.atom.res_num, g.atom.name) in amines_set}
            if recognized_amines != amines_set:
                raise ProtonationError(f'PROPKA failed to recognize introduced generic primary amines: {sorted(amines_set - recognized_amines)}')
            recognized_carboxylates = {(g.atom.res_num, g.atom.name) for g in conf.groups
                                       if g.type == 'OCO' and (g.atom.res_num, g.atom.name) in carboxylates_set}
            if recognized_carboxylates != carboxylates_set:
                raise ProtonationError(f'PROPKA failed to recognize introduced generic carboxylic acids: {sorted(carboxylates_set - recognized_carboxylates)}')
            recognized = recognized_amines if is_cat else recognized_carboxylates
            nterms = {(r['residue_ordinal'], r['atom']) for r in mapping['native_n_termini']}
            actual_nterms = {(g.atom.res_num, g.atom.name) for g in conf.groups if g.type == 'N+'}
            if actual_nterms != nterms:
                raise ProtonationError('PROPKA native N+ groups do not match the source peptide chain termini')
            expected_native = set()
            for r in mapping['residues']:
                parent = _ALIASES.get(r['native_state'], r['native_state'])
                rmode = r.get('source_mode')
                if rmode == 'cationize':
                    if parent in {'ASP', 'GLU', 'HIS', 'CYS', 'TYR', 'LYS', 'ARG'} and not (parent in {'ASP', 'GLU'} and 'side' in r['modified_groups']):
                        expected_native.add((r['residue_ordinal'], parent))
                    if r['context'] == 'c_terminal' and 'terminal' not in r['modified_groups']:
                        expected_native.add((r['residue_ordinal'], 'C-'))
                elif rmode == 'mixed':
                    # Both side chain (Asp/Glu/Lys) and modified terminus (N+ or C-) are already modified
                    pass
                elif rmode == 'anionize':
                    if parent in {'ASP', 'GLU', 'HIS', 'CYS', 'TYR', 'LYS', 'ARG'} and not (parent == 'LYS' and 'side' in r['modified_groups']):
                        expected_native.add((r['residue_ordinal'], parent))
                    if r['context'] == 'c_terminal':
                        expected_native.add((r['residue_ordinal'], 'C-'))
                else:
                    if parent in {'ASP', 'GLU', 'HIS', 'CYS', 'TYR', 'LYS', 'ARG'}:
                        expected_native.add((r['residue_ordinal'], parent))
                    if r['context'] == 'c_terminal':
                        expected_native.add((r['residue_ordinal'], 'C-'))
            observed_native = {(g.atom.res_num, g.residue_type.strip()) for g in conf.groups}
            if not expected_native.issubset(observed_native):
                raise ProtonationError(f'PROPKA failed to recognize native ionizable groups: {sorted(expected_native - observed_native)}')
            if fixed:
                for g in conf.groups:
                    key_pos = (g.atom.res_num, g.atom.name)
                    if key_pos in amines_set:
                        for a in g.interaction_atoms_for_acids + g.interaction_atoms_for_bases:
                            if a.element == 'H':
                                a.group_type = None
                        g.type, g.residue_type = 'ION', '1P'
                        g.titratable = g.model_pka_set = False
                        g.model_pka = 0.0
                        g.charge = 1
                        g.interaction_atoms_for_acids = g.interaction_atoms_for_bases = [g.atom]
                        g.atom.group_type = 'ION'
                    elif key_pos in carboxylates_set:
                        for a in g.interaction_atoms_for_acids + g.interaction_atoms_for_bases:
                            if a is not g.atom:
                                a.group_type = None
                        g.type, g.residue_type = 'ION', '1N'
                        g.titratable = g.model_pka_set = False
                        g.model_pka = 0.0
                        g.charge = -1
                        g.interaction_atoms_for_acids = g.interaction_atoms_for_bases = [g.atom]
                        g.atom.group_type = 'ION'
            mol.calculate_pka()
        by_ordinal = {r['residue_ordinal']: r for r in mapping['residues']}
        rows = []
        original_atoms = {(a['residue_ordinal'], a['propka_atom']): a['source_atom'] for a in mapping['atom_mapping']}
        has_both = bool(amines_set and carboxylates_set)
        for g in mol.conformations['AVR'].groups:
            if not g.titratable or g.atom.cysteine_bridge:
                continue
            key_pos = (g.atom.res_num, g.atom.name)
            in_amines = key_pos in amines_set
            in_carboxylates = key_pos in carboxylates_set
            row = dict(
                by_ordinal[g.atom.res_num], group=g.residue_type.strip(), atom=g.atom.name,
                pKa=float(g.pka_value), source_atom=original_atoms[g.atom.res_num, g.atom.name],
                **{flag_key: in_amines if is_cat else in_carboxylates},
            )
            if in_amines:
                row['introduced_amine'] = True
            if in_carboxylates:
                row['introduced_carboxylate'] = True
            if not math.isfinite(row['pKa']):
                raise ProtonationError('PROPKA produced a nonfinite pKa')
            row['protonated_fraction_HH'] = 1 / (1 + 10 ** max(-100, min(100, pH - row['pKa'])))
            rows.append(row)
        summary = dict(
            residue_count=len(mapping['residues']),
            heavy_atom_count=len(mapping['atom_mapping']),
            heavy_bonds=len(expected),
            **{group_key: mapping[group_key]},
        )
        if 'introduced_amines' in mapping and 'introduced_amines' not in summary:
            summary['introduced_amines'] = mapping['introduced_amines']
        if 'introduced_carboxylates' in mapping and 'introduced_carboxylates' not in summary:
            summary['introduced_carboxylates'] = mapping['introduced_carboxylates']
        if has_both:
            model_desc = (
                'Permanent +1 (ammonium) and -1 (carboxylate) ion-centre sensitivity control; introduced H-bond/titration terms omitted'
                if fixed else 'Standard generic primary-amine (N31) and carboxylic-acid (OCO) models'
            )
        elif amines_set:
            model_desc = 'Permanent +1 ion-centre sensitivity control; amine H-bond/titration terms omitted' if fixed else 'Standard generic primary-amine N31 model'
        elif carboxylates_set:
            model_desc = 'Permanent -1 ion-centre sensitivity control; carboxylate H-bond/titration terms omitted' if fixed else 'Standard generic carboxylic-acid OCO model'
        elif is_cat:
            model_desc = 'Permanent +1 ion-centre sensitivity control; amine H-bond/titration terms omitted' if fixed else 'Standard generic primary-amine N31 model'
        else:
            model_desc = 'Permanent -1 ion-centre sensitivity control; carboxylate H-bond/titration terms omitted' if fixed else 'Standard generic carboxylic-acid OCO model'
        disk_result = dict(
            mode=resolved_mode, pH=pH, propka_version=importlib.metadata.version('propka'),
            structure_sha256=mapping['structure_sha256'], mapping_file='mapping.json',
            mapping_summary=summary, predictions=rows,
            exact_heavy_graph_match=True, heavy_bonds=len(expected),
            **{rec_key: len(recognized), fix_key: fixed},
            recognized_total_introduced=len(recognized_amines) + len(recognized_carboxylates),
            model=model_desc,
            limitations='Single-structure empirical diagnostics; RESP charges are not PROPKA inputs; modified-group model has not been experimentally calibrated.',
        )
        if recognized_amines and 'recognized_added_amines' not in disk_result:
            disk_result['recognized_added_amines'] = len(recognized_amines)
        if recognized_carboxylates and 'recognized_added_carboxylates' not in disk_result:
            disk_result['recognized_added_carboxylates'] = len(recognized_carboxylates)
        _json(out / 'PROPKA_COMPLETE.json', disk_result)
        return dict(disk_result, mapping=mapping)
    except Exception as exc:
        _json(out / 'PROPKA_FAILED.json', dict(error_type=type(exc).__name__, message=str(exc)))
        raise
    finally:
        logger.removeHandler(handler)
        handler.close()
        logger.setLevel(old_level)
        logger.propagate = old_propagate


def assess_predictions(standard, fixed, previous_proposals=None, *, pH=7.4, supported_native_states=None, mode='cationize'):
    """Return proposals and safely applicable ordinal->state changes."""
    pH = float(pH)
    if not math.isfinite(pH):
        raise ValueError('pH must be finite')
    resolved_mode = normalize_mode(mode)
    is_cat = resolved_mode == 'cationize'
    flag_key = 'introduced_amine' if is_cat else 'introduced_carboxylate'
    supported = set(_HISTIDINES if supported_native_states is None else supported_native_states)
    previous = previous_proposals or {}
    previous = previous.get('proposed_native_states', previous)
    previous = {str(k): v for k, v in previous.items()}

    def key(r):
        return r['residue_ordinal'], r['group'].strip(), r['atom']

    def _is_introduced(r):
        return bool(r.get(flag_key) or r.get('introduced_amine') or r.get('introduced_carboxylate'))

    if len({key(r) for r in standard}) != len(standard) or len({key(r) for r in fixed}) != len(fixed):
        raise ProtonationError('Duplicate PROPKA group identity in model control')
    standard_native = {key(r) for r in standard if not _is_introduced(r)}
    fixed_native = {key(r) for r in fixed if not _is_introduced(r)}
    if standard_native != fixed_native:
        raise ProtonationError('Native group identities differ between PROPKA model controls')
    lookup = {key(r): r for r in fixed}
    proposals, applicable, decisions = {}, {}, []
    for r in standard:
        group = r['group'].strip()
        state = r.get('native_state', r['source_state'])
        d = {k: r.get(k) for k in ('residue_ordinal', 'chain_id', 'chain_ordinal', 'original_id', 'source_state')}
        d.update(group=group, atom=r['atom'], pKa_standard=float(r['pKa']), target_state=None)
        if _is_introduced(r) or group in {'N+', 'C-'}:
            if r.get('introduced_amine'):
                held_msg = 'Introduced amines remain +1; supplied native N/C terminal states are held.'
            elif r.get('introduced_carboxylate'):
                held_msg = 'Introduced succinyl carboxylates remain -1; supplied native N/C terminal states are held.'
            else:
                held_msg = ('Introduced amines remain +1; supplied native N/C terminal states are held.' if is_cat
                            else 'Introduced succinyl carboxylates remain -1; supplied native N/C terminal states are held.')
            d.update(status='held_fixed_group', reason=held_msg)
            decisions.append(d)
            continue
        control = lookup.get(key(r))
        if control is None:
            raise ProtonationError(f'Missing fixed-group control for native group {key(r)}')
        p1, p2 = float(r['pKa']), float(control['pKa'])
        if not math.isfinite(p1) or not math.isfinite(p2):
            raise ProtonationError('Nonfinite pKa in model control')
        d['pKa_fixed_control'] = p2
        neutral = max(p1, p2) <= pH - 1.0
        protonated = min(p1, p2) >= pH + 1.0
        target = None
        if group == 'HIS':
            target = 'HIP' if protonated else ('HID' if state == 'HID' else 'HIE') if neutral else None
        elif group == 'ASP':
            target = 'ASH' if protonated else 'ASP' if neutral else None
        elif group == 'GLU':
            target = 'GLH' if protonated else 'GLU' if neutral else None
        elif group == 'LYS':
            target = 'LYS' if protonated else 'LYN' if neutral else None
        elif group == 'CYS':
            target = 'CYS' if protonated else 'CYM' if neutral else None
        elif group == 'TYR':
            target = 'TYR' if protonated else 'TYM' if neutral else None
        elif group == 'ARG':
            target = 'ARG' if protonated else 'ARN' if neutral else None
        d['target_state'] = target
        if not protonated and not neutral:
            d.update(status='held_borderline_or_disagreement', reason='Both controls must support the same side of pH with a margin of at least 1 pH unit.')
        elif target is None:
            d.update(status='held_unmapped_group', reason='No validated native-state transition policy exists for this PROPKA group.')
        elif target == state:
            d.update(status='retained', reason='Both controls support the supplied state; neutral histidine tautomer is retained.')
        else:
            proposals[str(r['residue_ordinal'])] = target
            reason = 'Both controls agree at least 1 pH unit from target pH.'
            if group == 'HIS' and state == 'HIP' and target == 'HIE':
                reason += ' HIE is the documented default neutral tautomer; PROPKA does not select this tautomer.'
            if r.get('modified_residue'):
                rmode = r.get('source_mode')
                adj = ('doubly modified' if rmode == 'mixed' else
                       'amidated' if rmode == 'cationize' else
                       'acylated' if rmode == 'anionize' else
                       ('amidated' if is_cat else 'acylated'))
                article = 'a' if adj.startswith('doubly') else 'an'
                d.update(status='held_modified_template', reason=reason + f' A native-side state change on {article} {adj} residue needs a matching validated fitted template.')
            elif target not in supported:
                d.update(status='held_unsupported_state', reason=reason + ' The active backend has not declared this native protonation state supported.')
            elif previous.get(str(r['residue_ordinal'])) != target:
                d.update(status='proposed_awaiting_persistence', reason=reason + ' Retain supplied state until the same proposal recurs on the next chemical step.')
            else:
                applicable[str(r['residue_ordinal'])] = target
                d.update(status='applicable', reason=reason + ' The same change was predicted after two consecutive chemical steps.')
        decisions.append(d)
    return dict(
        proposed_native_states=proposals, applicable_native_states=applicable, decisions=decisions,
        target_pH=pH, margin_pKa_units=1.0, required_consecutive_steps=2,
        supported_native_states=sorted(supported),
        policy='Retain held states. Apply supported changes, reassign parameters, minimize and repeat the protonation check. Report predictions that lack a matching residue template.',
    )


def audit(structure, output_dir, previous_proposals=None, pH=7.4, *, supported_native_states=None, mode=None):
    """Run both controls and write one reviewable audit; do not mutate structure."""
    resolved_mode = _resolve_mode(structure, mode)
    is_cat = resolved_mode == 'cationize'
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=False)
    standard = calculate(structure, out / 'standard', pH=pH, fixed=False, mode=resolved_mode)
    rec_key = 'recognized_added_amines' if is_cat else 'recognized_added_carboxylates'
    ctrl_name = 'fixed_amine_control' if is_cat else 'fixed_carboxylate_control'
    group_key = 'introduced_amines' if is_cat else 'introduced_carboxylates'
    charge_key = 'introduced_amine_charge_e' if is_cat else 'introduced_carboxylate_charge_e'
    control_fields = ('propka_version', 'exact_heavy_graph_match', rec_key, 'model', 'limitations')
    if standard.get('recognized_total_introduced', standard[rec_key]) == 0:
        fixed = standard
        fixed_control = {f: standard[f] for f in control_fields}
        noun = 'amines' if is_cat else 'carboxylates'
        fixed_control.update(reused_from='standard',
                             model=f'Identical to standard model when zero introduced {noun} are present')
    else:
        fixed = calculate(structure, out / ctrl_name, pH=pH, fixed=True, mode=resolved_mode)
        fixed_control = {f: fixed[f] for f in control_fields}
    result = assess_predictions(
        standard['predictions'], fixed['predictions'], previous_proposals,
        pH=pH, supported_native_states=supported_native_states, mode=resolved_mode,
    )
    mapping = standard['mapping']
    summary = dict(
        mapping_file='standard/mapping.json',
        residue_count=len(mapping['residues']),
        heavy_atom_count=len(mapping['atom_mapping']),
        **{group_key: mapping[group_key]},
    )
    disk_result = dict(
        result,
        mode=resolved_mode,
        structure_sha256=standard['structure_sha256'],
        mapping_summary=summary,
        **{charge_key: 1 if is_cat else -1},
        native_terminal_states_held=True,
        controls={'standard': {f: standard[f] for f in control_fields}, ctrl_name: fixed_control},
    )
    disk_result['has_unsupported_proposals'] = any(
        d['status'] in {'held_modified_template', 'held_unsupported_state', 'held_unmapped_group'}
        for d in disk_result['decisions']
    )
    _json(out / 'proposals.json', disk_result)
    return dict(disk_result, mapping=mapping)
