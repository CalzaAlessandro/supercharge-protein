"""Portable GROMACS include files with isolated protein atom-type names."""
from __future__ import annotations

import copy
import io
from pathlib import Path


def _separate_cmap_types(structure):
    """GROMACS selects a CMAP grid by five atom types.

    ParmEd's types are shared between residues, so ff19SB grids that differ only
    by residue would collapse into one. Give each grid its own alpha-carbon type;
    Lennard-Jones values are unchanged and bonded terms are written inline.
    """
    grids={}
    type_to_index={}
    for term in structure.cmaps:
        tid=id(term.type)
        index=type_to_index.get(tid)
        if index is None:
            grid=(term.type.resolution,)+tuple(float(value) for value in term.type.grid)
            index=grids.setdefault(grid,len(grids))
            type_to_index[tid]=index
        atom=term.atom3
        if index and not atom.type.endswith(f'_M{index}'):  # The first grid keeps the original name.
            atom.atom_type=copy.copy(atom.atom_type)
            atom.atom_type.name=atom.type=f'{atom.type}_M{index}'
            if atom.atom_type._bond_type is not None:
                atom.atom_type._bond_type=atom.type


def write_gromacs(structure, directory):
    """Write global parameters, molecular definitions, system and coordinates.

    Bonded coefficients remain inline to avoid ambiguity with another molecule's
    bonded types. CMAP and all global nonbonded definitions stay in forcefield.itp.
    All protein chains share one molecule definition without adding any bonds.
    """
    import parmed as pmd

    directory=Path(directory)
    # ParmEd's generic deepcopy omits its symmetry attribute; its public copy
    # constructor also preserves a complete, independently typed Structure.
    isolated=structure.copy(pmd.Structure)
    copied_types={}
    for atom in isolated.atoms:
        new_type='CP_'+atom.type
        atom.type=new_type
        key=(id(atom.atom_type),new_type)
        cached=copied_types.get(key)
        if cached is None:
            cached=copy.copy(atom.atom_type)
            cached.name=new_type
            if cached._bond_type is not None:
                cached._bond_type='CP_'+cached._bond_type
            copied_types[key]=cached
        atom.atom_type=cached
    _separate_cmap_types(isolated)
    topology=pmd.gromacs.GromacsTopologyFile.from_structure(isolated)
    top=io.StringIO()
    molecule=io.StringIO()
    molecule.name='protein.itp'
    topology.write(top,parameters='inline',molfile=molecule,combine='all')
    include='#include "protein.itp"'
    before,separator,after=top.getvalue().partition(include)
    if not separator or '[ defaults ]' not in before:
        raise ValueError('GROMACS writer did not produce the expected molecular include layout')
    # Strip ParmEd's machine/user/command header; keep numeric data unchanged.
    globals_text=before[before.index('[ defaults ]'):]
    (directory/'forcefield.itp').write_text(
        '; supercharge-protein: physical global definitions for this protein.\n'
        '; Include exactly once, before all molecule definitions.\n'+globals_text)
    (directory/'protein.itp').write_text(
        '; supercharge-protein: protein molecule definitions, including modified residues.\n'
        '; Native atom order and connected molecular components are preserved.\n'+molecule.getvalue())
    (directory/'system.top').write_text(
        '; supercharge-protein: standalone topology with relative, portable includes.\n'
        '#include "forcefield.itp"\n#include "protein.itp"\n'+after)
    isolated.save(str(directory/'system.gro'),format='gro',overwrite=False,combine=True)
    (directory/'GROMACS_README.md').write_text('''# GROMACS files

`system.top` includes `forcefield.itp` (global defaults, protein atom types and
CMAP maps) and `protein.itp` (molecule definitions, atoms, bonds and other
intramolecular interactions). `system.gro` and `protein.pdb` have the same atom
order. Keep the files together; all include paths are relative.

For an independently parameterized ligand, retain exactly one compatible
`[ defaults ]` block. Add ligand global definitions before any molecule
definitions, include the ligand molecule ITP, and update `[ molecules ]` and
the complex coordinates consistently. Protein atom types use the `CP_` prefix;
avoid that namespace for ligand types. The ligand must be compatible with the
selected Amber force-field family, combination rule and 1-4 treatment. Adding
an ITP does not parameterize a ligand or create protein-ligand covalent bonds.

The protein ITP groups all input chains in one molecule definition while
preserving the original atom order and covalent graph; no interchain bonds are
created. It does not treat residues as independent molecules. The original
fitted residue libraries and complete Amber parameter bundle remain separate.
No dynamics protocol, ligand placement or small-molecule parameterization is
performed by this export.
''')
    return ['system.top','system.gro','forcefield.itp','protein.itp','GROMACS_README.md']
