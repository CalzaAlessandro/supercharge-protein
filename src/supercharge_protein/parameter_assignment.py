"""Profile-aware parameter assignment without changing fitted-template provenance."""
from __future__ import annotations

from functools import lru_cache
import os
from pathlib import Path
import xml.etree.ElementTree as E

import numpy as np

from .catalog import by_name, templates
from .forcefields import check_bonded_coverage, data_directory, load_forcefield, profile
from .modes import infer_mode_from_library
from .off import read_units


def _graph(structure):
    return {tuple(sorted((b.atom1.idx, b.atom2.idx))) for b in structure.bonds}


def _assigned_atom_types(ff, topology):
    """Use the actual graph match, including equivalent H-name permutations."""
    data = ff._SystemData(topology)
    ff._matchAllResiduesToTemplates(data, topology, {}, False)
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


def parameterize(structure, folder, force_field='ff14SB', implicit=False, names=None, *, mode=None):
    """Return (ParmEd structure, OpenMM System), preserving graph and fitted q."""
    profile(force_field)
    import parmed
    from openmm import unit
    from openmm.app import NoCutoff
    from parmed.tools.actions import changeRadii

    resolved_mode = infer_mode_from_library(folder) if mode is None else mode
    known = {s['name'] for s in templates(resolved_mode)}
    if names is None:
        names = sorted({residue.name for residue in structure.residues} & known)
    ff = load_forcefield(folder, force_field, implicit, names, mode=resolved_mode)
    topology = structure.topology
    renamed, residue_templates = {}, {}
    if implicit:
        for residue in topology.residues():
            if residue.name not in known:
                continue
            spec = by_name(residue.name, mode=resolved_mode)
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
    charges_by_name = {}
    for residue in typed.residues:
        if residue.name not in known:
            continue
        custom += 1
        charges = charges_by_name.get(residue.name)
        if charges is None:
            unit_data = read_units(Path(folder) / (residue.name + '.lib'))[residue.name]
            charges = {a['name']: a['initial_template_charge_e'] for a in unit_data['atoms']}
            charges_by_name[residue.name] = charges
        if set(charges) != {a.name for a in residue.atoms}:
            raise ValueError('Custom template atom names differ after assignment')
        errors.extend(abs(a.charge - charges[a.name]) for a in residue.atoms)
    error = max(errors, default=0.0)
    if error > 1e-7:
        raise ValueError('Parameter assignment changed fitted RESP charges')
    template_types = _assigned_atom_types(ff, topology)
    actual_cmap = sum(f.getNumTorsions() for f in system.getForces() if type(f).__name__ == 'CMAPTorsionForce')
    expected_cmap = _expected_cmap(ff, topology, force_field, atom_types=template_types)
    if actual_cmap != expected_cmap:
        raise ValueError(f'CMAP count mismatch: {actual_cmap} != {expected_cmap}')
    typed._supercharge_system = system
    typed._supercharge_atom_types = [template_types[i] for i in range(len(typed.atoms))]
    typed._supercharge_assignment = dict(
        mode=resolved_mode,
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
