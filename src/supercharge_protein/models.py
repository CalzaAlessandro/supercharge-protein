"""Build exact capped chemical models for cationization and anionization from Amber templates."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import numpy as np

from .catalog import templates
from .modes import normalize_mode
from .off import read_units

SUCCINYL_HEAVY = [
    ('1', 'C', 6, 'N'), ('2', 'O', 8, '1'), ('3', 'CT', 6, '1'),
    ('4', 'CT', 6, '3'), ('5', 'C', 6, '4'), ('6', 'O2', 8, '5'), ('7', 'O2', 8, '5'),
]
SUCCINYL_HYDROGEN = [('31', '3'), ('32', '3'), ('41', '4'), ('42', '4')]
CHAIN_TORSIONS = [
    ('CB', 'CG', 'CD', 'CE'), ('CG', 'CD', 'CE', 'NZ'), ('CD', 'CE', 'NZ', 'S1'),
    ('CE', 'NZ', 'S1', 'S3'), ('NZ', 'S1', 'S3', 'S4'), ('S1', 'S3', 'S4', 'S5'),
    ('CA', 'N', 'T1', 'T3'), ('N', 'T1', 'T3', 'T4'), ('T1', 'T3', 'T4', 'T5'),
]


def chain_torsions(atoms):
    """1-based atom-index quadruples of the introduced succinyl chain present in this capped model."""
    central = {a['name']: i + 1 for i, a in enumerate(atoms) if a['central']}
    return [[central[n] for n in quad] for quad in CHAIN_TORSIONS if all(n in central for n in quad)]


def amidation_atom_types(atoms, carbon, oxygen):
    if atoms[carbon]['atomic_number'] != 6 or atoms[oxygen]['atomic_number'] != 8:
        raise ValueError('Amidation requires a carbonyl carbon and oxygen')
    atoms[carbon]['amber_type'] = 'C'
    atoms[oxygen]['amber_type'] = 'O'


def acylation_atom_types(atoms, nitrogen):
    if atoms[nitrogen]['atomic_number'] != 7:
        raise ValueError('Acylation requires a nitrogen')
    atoms[nitrogen]['amber_type'] = 'N'


def build(spec, units, *, mode='cationize'):
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds

    resolved_mode = normalize_mode(mode)
    atoms, edges, positions = [], [], []

    def fragment(unit, residue, label, central=False):
        source = units[unit]
        offset = len(atoms)
        lut = {}
        for i, row in enumerate(source['atoms']):
            lut[row['name']] = offset + i
            atoms.append(dict(row, residue=residue, residue_index=label, central=central))
            positions.append(source['positions'][i])
        edges.extend((a + offset, b + offset) for a, b in source['bonds'])
        return lut

    name, context, parent = spec['name'], spec['context'], spec['parent']
    unit = spec['source_unit']
    special_thiolate = unit not in units and parent == 'CYM'
    if special_thiolate:
        unit = {'n_terminal': 'N', 'c_terminal': 'C', 'internal': ''}[context] + 'CYS'
    if unit not in units:
        raise ValueError('Missing Amber unit ' + unit)
    central = fragment(unit, name, 2, True)
    fixed = []
    if context != 'n_terminal':
        cap = fragment('ACE', 'ACE', 1)
        edges.append((cap['C'], central['N']))
        fixed.extend(cap.values())
    if context != 'c_terminal':
        cap = fragment('NME', 'NME', 3)
        edges.append((central['C'], cap['N']))
        fixed.extend(cap.values())
    if parent == 'CYX':
        partner = fragment('CYX', 'CYX', 5)
        a = fragment('ACE', 'ACE', 4)
        b = fragment('NME', 'NME', 6)
        edges.extend([(a['C'], partner['N']), (partner['C'], b['N']), (central['SG'], partner['SG'])])
        fixed.extend(partner.values())
        fixed.extend(a.values())
        fixed.extend(b.values())
    remove = set()
    if special_thiolate:
        remove.add(central['HG'])
        for aname in ('CB', 'SG'):
            native_a = next(a for a in units['CYM']['atoms'] if a['name'] == aname)
            atoms[central[aname]]['amber_type'] = native_a['amber_type']
            atoms[central[aname]]['initial_template_charge_e'] = native_a['initial_template_charge_e']

    if resolved_mode == 'cationize':
        def modify_carboxyl(carbon, oxygen, prefix):
            remove.add(central[oxygen])
            last = central[carbon]
            retained = {'OD2': 'OD1', 'OE2': 'OE1', 'OXT': 'O'}[oxygen]
            amidation_atom_types(atoms, central[carbon], central[retained])
            pattern = [('N', 'N', 1), ('C', 'JC', 2), ('C', 'CT', 2), ('N', 'N3', 3)]
            for j, (element, atype, nh) in enumerate(pattern, 1):
                idx = len(atoms)
                an = f'{prefix}{j}'
                atoms.append(dict(name=an, amber_type=atype, atomic_number={'N': 7, 'C': 6}[element],
                                  initial_template_charge_e=0., residue=name, residue_index=2, central=True))
                positions.append([0., 0., 0.])
                edges.append((last, idx))
                last = idx
                for h in range(nh):
                    hi = len(atoms)
                    ht = 'H' if element == 'N' else ('H1' if j == 2 else 'HP')
                    atoms.append(dict(name=f'H{prefix}{j}{h + 1}', amber_type=ht, atomic_number=1,
                                      initial_template_charge_e=0., residue=name, residue_index=2, central=True))
                    positions.append([0., 0., 0.])
                    edges.append((idx, hi))

        for group in spec['modified_groups']:
            if group == 'side':
                modify_carboxyl('CG' if parent == 'ASP' else 'CD', 'OD2' if parent == 'ASP' else 'OE2', 'S')
            else:
                modify_carboxyl('C', 'OXT', 'T')
    else:
        def modify_amine(nitrogen, prefix):
            n = central[nitrogen]
            hydrogens = sorted(
                (atoms[j]['name'], j)
                for a_, b_ in edges for i, j in ((a_, b_), (b_, a_))
                if i == n and atoms[j]['atomic_number'] == 1
            )
            kept = 0 if parent == 'PRO' else 1
            if len(hydrogens) < kept + 1:
                raise ValueError('Amine has too few hydrogens to acylate: ' + nitrogen)
            for _hname, j in hydrogens[kept:]:
                remove.add(j)
            for _hname, j in hydrogens[:kept]:
                atoms[j]['amber_type'] = 'H'
            acylation_atom_types(atoms, n)
            if nitrogen == 'NZ':
                for cname in ('CB', 'CG', 'CD', 'CE'):
                    if atoms[central[cname]]['amber_type'] == 'C8':
                        atoms[central[cname]]['amber_type'] = 'ZC' if cname == 'CE' else 'CT'
            for c in [j for a_, b_ in edges for i, j in ((a_, b_), (b_, a_)) if i == n and atoms[j]['atomic_number'] == 6]:
                for a_, b_ in edges:
                    for i, j in ((a_, b_), (b_, a_)):
                        if i == c and atoms[j]['atomic_number'] == 1 and atoms[j]['amber_type'] == 'HP':
                            atoms[j]['amber_type'] = 'H1'
            index = {}
            for label, atype, z, parent_label in SUCCINYL_HEAVY:
                idx = len(atoms)
                index[label] = idx
                an = f'{prefix}{label}'
                atoms.append(dict(name=an, amber_type=atype, atomic_number=z, initial_template_charge_e=0.,
                                  residue=name, residue_index=2, central=True))
                positions.append([0., 0., 0.])
                edges.append((n if parent_label == 'N' else index[parent_label], idx))
            for suffix, parent_label in SUCCINYL_HYDROGEN:
                hi = len(atoms)
                atoms.append(dict(name=f'H{prefix}{suffix}', amber_type='HC', atomic_number=1,
                                  initial_template_charge_e=0., residue=name, residue_index=2, central=True))
                positions.append([0., 0., 0.])
                edges.append((index[parent_label], hi))

        for group in spec['modified_groups']:
            if group == 'side':
                modify_amine('NZ', 'S')
            else:
                modify_amine('N', 'T')

    keep = [i for i in range(len(atoms)) if i not in remove]
    renumber = {old: new for new, old in enumerate(keep)}
    atoms = [atoms[i] for i in keep]
    edges = [(renumber[a], renumber[b]) for a, b in edges if a in renumber and b in renumber]
    positions = np.array([positions[i] for i in keep])
    central = {k: renumber[v] for k, v in central.items() if v in renumber}
    fixed = [renumber[i] for i in fixed]

    rw = Chem.RWMol()
    for a in atoms:
        rw.AddAtom(Chem.Atom(a['atomic_number']))
    for a, b in edges:
        rw.AddBond(a, b, Chem.BondType.SINGLE)
    mol = rw.GetMol()
    conf = Chem.Conformer(len(atoms))
    for i, x in enumerate(positions):
        conf.SetAtomPosition(i, x)
    mol.AddConformer(conf)
    rdDetermineBonds.DetermineBondOrders(mol, charge=spec['formal_charge'], allowChargedFragments=True, embedChiral=False)
    mol.UpdatePropertyCache(strict=False)
    Chem.SanitizeMol(mol)
    Chem.AssignAtomChiralTagsFromStructure(mol)
    for a in mol.GetAtoms():
        if atoms[a.GetIdx()]['name'] not in ('CA', 'CB'):
            a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    expected = {i: a.GetProp('_CIPCode') for i, a in enumerate(mol.GetAtoms()) if a.HasProp('_CIPCode')}
    Chem.SanitizeMol(mol)
    if Chem.GetFormalCharge(mol) != spec['formal_charge']:
        raise ValueError('Incorrect model formal charge')
    if abs(sum(atoms[i]['initial_template_charge_e'] for i in fixed)) > 2e-5:
        raise ValueError('Caps/partner are not charge neutral')
    for i, a in enumerate(atoms):
        a['index'] = i + 1
    phi = []
    if resolved_mode == 'cationize' and parent == 'PRO':
        tip = next(i for i, a in enumerate(atoms) if a['central'] and a['name'] == 'T1')
        phi.append([central['N'], central['CA'], central['C'], tip])
    elif context != 'n_terminal':
        ace = next(i for i, a in enumerate(atoms) if a['residue_index'] == 1 and a['name'] == 'C')
        phi.append([ace, central['N'], central['CA'], central['C']])
    else:
        nme = next(i for i, a in enumerate(atoms) if a['residue'] == 'NME' and a['name'] == 'N')
        phi.append([central['N'], central['CA'], central['C'], nme])
    mapping = dict(
        **spec, mode=resolved_mode, atoms=atoms, bonds=[[a + 1, b + 1] for a, b in edges],
        bond_orders=[mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble() for a, b in edges],
        caps=[[i + 1 for i in fixed]], central_atoms=[i + 1 for i, a in enumerate(atoms) if a['central']],
        chirality_CIP={str(i + 1): x for i, x in expected.items()},
        torsions=[[v + 1 for v in t] for t in phi],
        charge=spec['formal_charge'], multiplicity=1,
        source_note='Amber installed residue types and native atoms; ACE/NME or explicit neutral disulfide partner fixed during RESP',
    )
    if resolved_mode == 'anionize':
        mapping['chain_torsions'] = chain_torsions(atoms)
    return mol, mapping


def prepare(output, amberhome=None, names=None, *, mode='cationize'):
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolTransforms

    resolved_mode = normalize_mode(mode)
    amberhome = Path(amberhome or os.environ['AMBERHOME'])
    lib = amberhome / 'dat/leap/lib'
    units, sources = {}, {}
    for filename in ('amino12.lib', 'aminont12.lib', 'aminoct12.lib'):
        path = lib / filename
        units.update(read_units(path))
        sources[filename] = hashlib.sha256(path.read_bytes()).hexdigest()
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    records = []
    generation_sha = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    for spec in templates(resolved_mode):
        name = spec['name']
        if spec.get('reused_from') or (names and name not in names):
            continue
        dest = output / name
        if dest.exists():
            if ((dest / 'atom_mapping.json').exists()
                    and json.loads((dest / 'atom_mapping.json').read_text()).get('generation_sha256') == generation_sha
                    and all((dest / c / 'opt_esp.gjf').exists() for c in ('alpha', 'extended'))):
                old = json.loads((dest / 'atom_mapping.json').read_text())
                records.append(dict(name=name, atoms=len(old['atoms']), charge=old['formal_charge']))
                continue
            failed = output.parent / 'model_failures'
            failed.mkdir(exist_ok=True)
            index = 1
            while (failed / f'{name}_{index:03d}').exists():
                index += 1
            dest.rename(failed / f'{name}_{index:03d}')
        mol, mapping = build(spec, units, mode=resolved_mode)
        mapping['source_library_sha256'] = sources
        mapping['generation_sha256'] = generation_sha
        dest.mkdir()
        for j, label in enumerate(('alpha', 'extended')):
            m = Chem.Mol(mol)
            m.RemoveAllConformers()
            params = AllChem.ETKDGv3()
            params.randomSeed = 27411 + j
            params.enforceChirality = True
            if AllChem.EmbedMolecule(m, params) != 0:
                raise ValueError('Embedding failed ' + name)
            if AllChem.MMFFHasAllMoleculeParams(m):
                AllChem.MMFFOptimizeMolecule(m, mmffVariant='MMFF94s', maxIters=2000)
                method = 'MMFF94s'
            else:
                AllChem.UFFOptimizeMolecule(m, maxIters=2000)
                method = 'UFF'
            if resolved_mode == 'cationize':
                target = (-45. if spec['context'] == 'n_terminal' or spec['parent'] == 'PRO' else -60.) if j == 0 else 135.
            else:
                target = (-45. if spec['context'] == 'n_terminal' else -60.) if j == 0 else 135.
            for t in mapping['torsions']:
                rdMolTransforms.SetDihedralDeg(m.GetConformer(), *(i - 1 for i in t), target)
            for t in mapping.get('chain_torsions', []):
                rdMolTransforms.SetDihedralDeg(m.GetConformer(), *(i - 1 for i in t), 180.)
            Chem.AssignStereochemistryFrom3D(m)
            for i, expected in mapping['chirality_CIP'].items():
                atom = m.GetAtomWithIdx(int(i) - 1)
                if not atom.HasProp('_CIPCode') or atom.GetProp('_CIPCode') != expected:
                    raise ValueError('Stereochemistry changed ' + name)
            xyz = np.array(m.GetConformer().GetPositions())
            folder = dest / label
            folder.mkdir()
            Chem.MolToMolFile(m, str(folder / 'initial.mol'))
            for a, b in mapping['bonds']:
                d = np.linalg.norm(xyz[a - 1] - xyz[b - 1])
                limit = 2.3 if 16 in (mapping['atoms'][a - 1]['atomic_number'], mapping['atoms'][b - 1]['atomic_number']) else 1.9
                if not 0.7 < d < limit:
                    raise ValueError(f'Bad starting bond {name} {a} {b}: {d}')
            zwitterion = spec['formal_charge'] == 0
            if zwitterion:
                route = '#p HF/6-31G(d) SCRF=(PCM,Solvent=Water) Opt=(ModRedundant,CalcFC,MaxCycles=250) SCF=(Tight,XQC) NoSymm'
            else:
                route = '#p HF/6-31G(d) Opt=(ModRedundant,CalcFC,MaxCycles=250) SCF=(Tight,XQC) NoSymm Pop=MK IOp(6/33=2,6/42=6)'
            text = f'%chk=state.chk\n%mem=12GB\n%nprocshared=16\n{route}\n\n{name} {label} capped model\n\n{spec["formal_charge"]} 1\n'
            text += ''.join(f'{a["atomic_number"]} {x[0]:.9f} {x[1]:.9f} {x[2]:.9f}\n' for a, x in zip(mapping['atoms'], xyz))
            all_torsions = mapping['torsions'] + mapping.get('chain_torsions', [])
            constraints = ''.join('D ' + ' '.join(map(str, t)) + ' F\n' for t in all_torsions)
            for atom in m.GetAtoms():
                if atom.GetAtomicNum() in (7, 8, 16):
                    for neighbor in atom.GetNeighbors():
                        if neighbor.GetAtomicNum() == 1:
                            constraints += f'B {atom.GetIdx() + 1} {neighbor.GetIdx() + 1} F\n'
            text += '\n' + constraints + '\n'
            if zwitterion:
                text += (
                    f'--Link1--\n%chk=state.chk\n%mem=12GB\n%nprocshared=16\n'
                    f'#p HF/6-31G(d) Geom=Check Guess=Read SCF=(Tight,XQC) NoSymm Pop=MK IOp(6/33=2,6/42=6)\n\n'
                    f'{name} {label} gas-phase MK ESP on PCM geometry\n\n{spec["formal_charge"]} 1\n\n'
                )
            (folder / 'opt_esp.gjf').write_text(text)
            (folder / 'initial_geometry.json').write_text(json.dumps(dict(
                method=method, mode=resolved_mode, formal_charge=spec['formal_charge'],
                frozen_angle_deg=target, frozen_chain_torsions=len(mapping.get('chain_torsions', [])),
                pcm_geometry_opt=zwitterion, production_forcefield=False,
            ), indent=2))
        (dest / 'atom_mapping.json').write_text(json.dumps(mapping, indent=2) + '\n')
        records.append(dict(name=name, atoms=len(mapping['atoms']), charge=spec['formal_charge']))
    (output / 'models.json').write_text(json.dumps(records, indent=2) + '\n')
    return records
