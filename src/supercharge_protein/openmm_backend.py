"""Parameter assignment without Amber executables."""
from __future__ import annotations

import io
import os
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np

from .catalog import by_name
from .modes import infer_mode_from_library
from .off import read_units

LEGACY_ATOMS = {
    'ASC': {'N': 'N1', 'CA': 'C1', 'C': 'C2', 'O': 'O1'},
    'GLC': {'N': 'N1', 'CA': 'C1', 'C': 'C2', 'O': 'O1'},
    'ASX': {'N': 'N1', 'CA': 'C1', 'C': 'C2', 'O': 'O1'},
    'LET': {'N': 'N1', 'CA': 'C1', 'C': 'C2', 'O': 'O1'},
}


def template_xml(folder, names=None, *, mode=None):
    from .forcefields import _parsed_native_xml, append_frcmod_xml, data_directory, load_frcmod_bundle, profile
    resolved_mode = infer_mode_from_library(folder) if mode is None else mode
    root = ET.Element('ForceField')
    bundle = load_frcmod_bundle(folder)
    if any(bundle.values()):
        xml_path = data_directory() / profile('ff14SB')['xml']
        stamp = os.stat(xml_path)
        native = _parsed_native_xml(os.fspath(xml_path), stamp.st_mtime_ns, stamp.st_size)
        append_frcmod_xml(root, bundle, native, include_nonbonded=True)
    residues = ET.SubElement(root, 'Residues')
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
        roles = LEGACY_ATOMS.get(name, {}) if resolved_mode == 'cationize' else {}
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
