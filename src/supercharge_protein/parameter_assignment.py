"""Profile-aware parameter assignment without changing fitted-template provenance."""
from __future__ import annotations

from functools import lru_cache
import os
from pathlib import Path
import xml.etree.ElementTree as E

import numpy as np

from .catalog import by_name, find_any, use_parameter_libraries
from .forcefields import check_bonded_coverage, data_directory, load_forcefield, profile
from .modes import infer_mode_from_library, normalize_mode
from .off import read_units
from .resources import companion_parameters, mixed_parameters


def _residue_template_owners(structure):
    """Determine (owner_mode, name) for every modified residue in ``structure``.

    Uses inter-residue peptide connectivity to disambiguate ASZ/GLZ
    (n_terminal in anionize vs c_terminal in cationize) and rejects any
    same-structure 3-letter name collision.
    """
    residues = list(structure.residues)
    res_index = {id(r): idx for idx, r in enumerate(residues)}
    has_prev = [False] * len(residues)
    has_next = [False] * len(residues)
    for bond in structure.bonds:
        r1 = res_index[id(bond.atom1.residue)]
        r2 = res_index[id(bond.atom2.residue)]
        if r1 == r2:
            continue
        n1, n2 = bond.atom1.name.strip(), bond.atom2.name.strip()
        if n1 in {'C', 'C2'} and n2 in {'N', 'N1'}:
            has_next[r1] = True
            has_prev[r2] = True
        elif n1 in {'N', 'N1'} and n2 in {'C', 'C2'}:
            has_prev[r1] = True
            has_next[r2] = True
    owners = {}
    name_to_mode = {}
    for idx, residue in enumerate(residues):
        name = str(residue.name).strip()
        matches = find_any(name)
        if not matches:
            continue
        if len(matches) == 1:
            owner_mode = matches[0][0]
        else:
            if not has_prev[idx] and not has_next[idx]:
                raise ValueError(
                    f'Ambiguous isolated residue template {name}: cannot distinguish N- vs C-terminal context without peptide bonds'
                )
            context = 'n_terminal' if not has_prev[idx] else ('c_terminal' if not has_next[idx] else 'internal')
            by_ctx = [m for m, s in matches if s['context'] == context]
            if len(by_ctx) != 1:
                raise ValueError(f'Ambiguous residue template {name} in peptide context {context}')
            owner_mode = by_ctx[0]
        prev = name_to_mode.get(name)
        if prev is not None and prev != owner_mode:
            raise ValueError(
                f'Residue name collision: {name} cannot represent both {prev} and {owner_mode} in one topology'
            )
        name_to_mode[name] = owner_mode
        owners[idx] = (owner_mode, name)
    return owners


def _graph(structure):
    return {tuple(sorted((b.atom1.idx, b.atom2.idx))) for b in structure.bonds}


def _assigned_atom_types(ff, topology, residue_templates=None):
    """Use the actual graph match, including equivalent H-name permutations."""
    data = ff._SystemData(topology)
    ff._matchAllResiduesToTemplates(data, topology, residue_templates or {}, False)
    return {a.index: data.atomType[a] for a in topology.atoms()}


@lru_cache(maxsize=8)
def _cmap_rules(xml_path_str, mtime_ns, size):
    """Cache CMAP torsion matching tuples from a force-field XML file."""
    root = E.parse(xml_path_str).getroot()
    return tuple(
        (r.get('type2'), r.get('type3'), r.get('type4'), r.get('class1'), r.get('class5'))
        for r in root.findall('CMAPTorsionForce/Torsion')
    )


def _expected_cmap(ff, topology, force_field, *, atom_types=None):
    if not profile(force_field)['cmap']:
        return 0
    xml_path = data_directory() / profile(force_field)['xml']
    stamp = os.stat(xml_path)
    rules = _cmap_rules(os.fspath(xml_path), stamp.st_mtime_ns, stamp.st_size)
    if atom_types is None:
        atom_types = _assigned_atom_types(ff, topology)
    graph = {a.index: set() for a in topology.atoms()}
    for first, second in topology.bonds():
        graph[first.index].add(second.index)
        graph[second.index].add(first.index)
    classes = {i: ff._atomTypes[t].atomClass for i, t in atom_types.items()}
    by_mid = {}
    for type2, type3, type4, class1, class5 in rules:
        by_mid.setdefault((type2, type3, type4), []).append((class1, class5))
    count = 0
    for middle in graph:
        type3 = atom_types[middle]
        for second in graph[middle]:
            type2 = atom_types[second]
            for fourth in graph[middle] - {second}:
                matching = by_mid.get((type2, type3, atom_types[fourth]))
                if not matching:
                    continue
                for class1, class5 in matching:
                    firsts = [i for i in graph[second] - {middle, fourth} if classes[i] == class1]
                    fifths = [i for i in graph[fourth] - {middle, second} if classes[i] == class5]
                    count += sum(first != fifth for first in firsts for fifth in fifths)
    return count


def parameterize(structure, folder, force_field='ff14SB', implicit=False, names=None, *,
                 mode=None, extra_folder=None, mixed_folder=None):
    """Return (ParmEd structure, OpenMM System), preserving graph and fitted q."""
    resolved_mode = normalize_mode(infer_mode_from_library(folder) if mode is None else mode)
    other_mode = 'anionize' if resolved_mode == 'cationize' else 'cationize'
    lib_kwargs = {resolved_mode: folder}
    if extra_folder is not None:
        lib_kwargs[other_mode] = extra_folder
    if mixed_folder is not None:
        lib_kwargs['mixed'] = mixed_folder
    with use_parameter_libraries(**lib_kwargs):
        return _parameterize_impl(
            structure, folder, force_field=force_field, implicit=implicit, names=names,
            mode=resolved_mode, extra_folder=extra_folder, mixed_folder=mixed_folder,
        )


def _parameterize_impl(structure, folder, force_field='ff14SB', implicit=False, names=None, *,
                       mode=None, extra_folder=None, mixed_folder=None):
    profile(force_field)
    import parmed
    from openmm import unit
    from openmm.app import NoCutoff
    from parmed.tools.actions import changeRadii

    resolved_mode = normalize_mode(infer_mode_from_library(folder) if mode is None else mode)
    other_mode = 'anionize' if resolved_mode == 'cationize' else 'cationize'
    owners = _residue_template_owners(structure)
    used_modes = {owner_mode for owner_mode, _ in owners.values()}
    has_mixed_tpl = 'mixed' in used_modes
    has_other = (other_mode in used_modes) or has_mixed_tpl
    resolved_extra = Path(extra_folder) if extra_folder is not None else (
        companion_parameters(folder, resolved_mode) if has_other else None
    )
    resolved_mixed = Path(mixed_folder) if mixed_folder is not None else (
        mixed_parameters(folder) if has_mixed_tpl else None
    )
    if has_other and resolved_extra is None:
        raise ValueError(f'Structure contains {other_mode}/mixed modified residues but no {other_mode} parameter library was found')
    if has_mixed_tpl and resolved_mixed is None:
        raise ValueError('Structure contains mixed bivalent residues (ASM/GLM/LYM) but no mixed parameter library was found')
    folders = {resolved_mode: Path(folder)}
    if resolved_extra is not None:
        folders[other_mode] = resolved_extra
    if resolved_mixed is not None:
        folders['mixed'] = resolved_mixed

    if has_other or has_mixed_tpl:
        sources = sorted(set(owners.values()))
        if names is not None:
            for name in names:
                if not any(n == name for _, n in sources):
                    sources.append((resolved_mode, name))
        ff = load_forcefield(
            folder, force_field, implicit, None,
            mode=resolved_mode, extra_folder=resolved_extra, mixed_folder=resolved_mixed,
            template_sources=sources,
        )
    else:
        if names is None:
            names = sorted({name for _, name in owners.values()})
        ff = load_forcefield(folder, force_field, implicit, names, mode=resolved_mode)
    topology = structure.topology
    renamed, residue_templates = {}, {}
    if implicit:
        for idx, residue in enumerate(topology.residues()):
            owner_entry = owners.get(idx)
            if owner_entry is None:
                continue
            owner_mode, _ = owner_entry
            spec = by_name(residue.name, mode=owner_mode)
            renamed[residue] = residue.name
            residue_templates[residue] = residue.name
            residue.name = spec['parent']
    try:
        system = ff.createSystem(
            topology, nonbondedMethod=NoCutoff, constraints=None,
            rigidWater=False, removeCMMotion=False, residueTemplates=residue_templates,
        )
    finally:
        for residue, name in renamed.items():
            residue.name = name
    check_bonded_coverage(system, topology)
    typed = parmed.openmm.load_topology(
        topology, system, xyz=np.asarray(structure.coordinates) * unit.angstrom
    )
    changeRadii(typed, 'mbondi2').execute()
    if len(typed.atoms) != len(structure.atoms) or _graph(typed) != _graph(structure):
        raise ValueError('Parameter assignment changed the covalent graph or atom order')
    identity = [(a.residue.name, a.name, a.atomic_number) for a in structure.atoms]
    if [(a.residue.name, a.name, a.atomic_number) for a in typed.atoms] != identity:
        raise ValueError('Parameter assignment changed atom identity or order')
    errors = []
    custom = 0
    charges_by_key = {}
    for idx, residue in enumerate(typed.residues):
        owner_entry = owners.get(idx)
        if owner_entry is None:
            continue
        owner_mode, name = owner_entry
        custom += 1
        charges = charges_by_key.get(owner_entry)
        if charges is None:
            unit_data = read_units(folders[owner_mode] / (name + '.lib'))[name]
            charges = {a['name']: a['initial_template_charge_e'] for a in unit_data['atoms']}
            charges_by_key[owner_entry] = charges
        if set(charges) != {a.name for a in residue.atoms}:
            raise ValueError('Custom template atom names differ after assignment')
        errors.extend(abs(a.charge - charges[a.name]) for a in residue.atoms)
    error = max(errors, default=0.0)
    if error > 1e-7:
        raise ValueError('Parameter assignment changed fitted RESP charges')
    template_types = _assigned_atom_types(ff, topology, residue_templates)
    actual_cmap = sum(f.getNumTorsions() for f in system.getForces() if type(f).__name__ == 'CMAPTorsionForce')
    expected_cmap = _expected_cmap(ff, topology, force_field, atom_types=template_types)
    if actual_cmap != expected_cmap:
        raise ValueError(f'CMAP count mismatch: {actual_cmap} != {expected_cmap}')
    typed._supercharge_system = system
    typed._supercharge_atom_types = [template_types[i] for i in range(len(typed.atoms))]
    typed._supercharge_assignment = dict(
        mode=resolved_mode,
        mixed=has_other,
        force_field=force_field,
        implicit_GBn2=bool(implicit),
        custom_residues=custom,
        max_custom_charge_error_e=error,
        cmap_terms=actual_cmap,
        expected_cmap_terms=expected_cmap,
        custom_charge_reference='ff14SB RESP',
        transfer='native parent-context types; fitted custom charges retained',
    )
    return typed, system
