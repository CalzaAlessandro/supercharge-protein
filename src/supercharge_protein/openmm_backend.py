"""Parameter assignment without Amber executables."""
from __future__ import annotations

import io
import os
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np

from .catalog import by_name, use_parameter_libraries
from .modes import infer_mode_from_library
from .off import read_units

LEGACY_ATOMS = {
    'ASC': {'N': 'N1', 'CA': 'C1', 'C': 'C2', 'O': 'O1'},
    'GLC': {'N': 'N1', 'CA': 'C1', 'C': 'C2', 'O': 'O1'},
    'ASX': {'N': 'N1', 'CA': 'C1', 'C': 'C2', 'O': 'O1'},
    'LET': {'N': 'N1', 'CA': 'C1', 'C': 'C2', 'O': 'O1'},
}


def template_xml(folder, names=None, *, mode=None, extra_folder=None, mixed_folder=None, template_sources=None):
    from .forcefields import _parsed_native_xml, append_frcmod_xml, data_directory, load_frcmod_bundle, profile
    resolved_mode = infer_mode_from_library(folder) if mode is None else mode
    other_mode = 'anionize' if resolved_mode == 'cationize' else 'cationize'
    folders = {resolved_mode: Path(folder)}
    if extra_folder is not None:
        folders[other_mode] = Path(extra_folder)
    if mixed_folder is not None:
        folders['mixed'] = Path(mixed_folder)
    root = ET.Element('ForceField')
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
    if any(bundle.values()):
        xml_path = data_directory() / profile('ff14SB')['xml']
        stamp = os.stat(xml_path)
        native = _parsed_native_xml(os.fspath(xml_path), stamp.st_mtime_ns, stamp.st_size)
        append_frcmod_xml(root, bundle, native, include_nonbonded=True)
    residues = ET.SubElement(root, 'Residues')
    if template_sources is not None:
        entries = list(template_sources)
        seen_names = set()
        for owner_mode, name in entries:
            if name in seen_names:
                raise ValueError(f'Duplicate template name in ForceField XML: {name}')
            seen_names.add(name)
            if owner_mode not in folders:
                raise ValueError(f'Missing parameter directory for {owner_mode} template {name}')
            lib_path = folders[owner_mode] / f'{name}.lib'
            if not lib_path.is_file():
                raise ValueError(f'Requested template {name} ({owner_mode}) is unavailable')
            spec = by_name(name, mode=owner_mode)
            unit = read_units(lib_path)[name]
            r = ET.SubElement(residues, 'Residue', name=name)
            for a in unit['atoms']:
                ET.SubElement(r, 'Atom', name=a['name'], type='protein-' + a['amber_type'],
                              charge=str(a['initial_template_charge_e']))
            for a, b in unit['bonds']:
                ET.SubElement(r, 'Bond', atomName1=unit['atoms'][a]['name'], atomName2=unit['atoms'][b]['name'])
            roles = LEGACY_ATOMS.get(name, {}) if (owner_mode == 'cationize' and spec.get('reused_from')) else {}
            if spec['context'] != 'n_terminal':
                ET.SubElement(r, 'ExternalBond', atomName=roles.get('N', 'N'))
            if spec['context'] != 'c_terminal':
                ET.SubElement(r, 'ExternalBond', atomName=roles.get('C', 'C'))
            if spec['parent'] == 'CYX':
                ET.SubElement(r, 'ExternalBond', atomName='SG')
        return ET.tostring(root, encoding='unicode')
    count = 0
    for p in sorted(Path(folder).glob('*.lib')):
        if names is not None and p.stem not in names:
            continue
        name = p.stem
        spec = by_name(name, mode=resolved_mode)
        unit = read_units(p)[name]
        r = ET.SubElement(residues, 'Residue', name=name)
        for a in unit['atoms']:
            ET.SubElement(r, 'Atom', name=a['name'], type='protein-' + a['amber_type'],
                          charge=str(a['initial_template_charge_e']))
        for a, b in unit['bonds']:
            ET.SubElement(r, 'Bond', atomName1=unit['atoms'][a]['name'], atomName2=unit['atoms'][b]['name'])
        roles = LEGACY_ATOMS.get(name, {}) if (resolved_mode == 'cationize' and spec.get('reused_from')) else {}
        if spec['context'] != 'n_terminal':
            ET.SubElement(r, 'ExternalBond', atomName=roles.get('N', 'N'))
        if spec['context'] != 'c_terminal':
            ET.SubElement(r, 'ExternalBond', atomName=roles.get('C', 'C'))
        if spec['parent'] == 'CYX':
            ET.SubElement(r, 'ExternalBond', atomName='SG')
        count += 1
    if names is not None and count != len(set(names)):
        raise ValueError('One or more requested templates are unavailable')
    return ET.tostring(root, encoding='unicode')


def forcefield(folder, implicit=False, names=None, *, mode=None):
    from openmm.app import ForceField
    files = ['amber14/protein.ff14SB.xml']
    if implicit:
        files.append('implicit/gbn2.xml')
    return ForceField(*files, io.StringIO(template_xml(folder, names, mode=mode)))


def parameterize(structure, folder, implicit=False, names=None, *, mode=None):
    import parmed
    from openmm.app import NoCutoff
    from openmm import unit
    resolved_mode = infer_mode_from_library(folder) if mode is None else mode
    kw = {resolved_mode: folder}
    with use_parameter_libraries(**kw):
        ff = forcefield(folder, implicit, names, mode=resolved_mode)
        topology = structure.topology
        # GBn2 uses the parent ARG name for guanidinium H radii. Keep explicit
        # modified templates for matching while exposing parent names to GB rules.
        renamed = {}
        residue_templates = {}
        if implicit:
            for residue in topology.residues():
                try:
                    spec = by_name(residue.name, mode=resolved_mode)
                except StopIteration:
                    continue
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
    from .forcefields import check_bonded_coverage
    check_bonded_coverage(system, topology)
    typed = parmed.openmm.load_topology(topology, system, xyz=np.asarray(structure.coordinates) * unit.angstrom)
    from parmed.tools.actions import changeRadii
    changeRadii(typed, 'mbondi2').execute()
    return typed, system
