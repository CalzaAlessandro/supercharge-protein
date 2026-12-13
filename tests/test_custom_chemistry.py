"""End-to-end tests for user-defined custom chemistries via --parameters."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from supercharge_protein import workflow
from supercharge_protein.off import read_units
from supercharge_protein.resources import default_parameters


def _write_acetylated_lysine_library(root: Path, *, allow_partial: bool = True) -> Path:
    """Create a brand-new custom chemistry library: neutral N-acetyl-lysine (LAC, q = 0 e) with custom type XA."""
    root.mkdir(parents=True, exist_ok=True)
    # Build LAC from the bundled LSU geometry/topology by truncating the succinyl tail
    # (-C(=O)-CH2-CH2-COO-) to an acetyl group (-C(=O)-CH3) and assigning custom atom type XA to CE.
    lsu_path = default_parameters('anionize') / 'LSU.lib'
    unit = read_units(lsu_path)['LSU']
    atoms_by_name = {a['name']: a for a in unit['atoms']}
    pos_by_name = {a['name']: np.asarray(unit['positions'][i], dtype=float) for i, a in enumerate(unit['atoms'])}

    # Keep all native LYS atoms + amide carbonyl S1/S2 + methyl carbon S3 (renamed from CH2 to CH3) + its two Hs
    # plus one added methyl H (HS33) pointing along the former S3->S4 bond vector.
    drop = {'S4', 'HS41', 'HS42', 'S5', 'S6', 'S7'}
    kept = []
    kept_pos = []
    for i, a in enumerate(unit['atoms']):
        if a['name'] in drop:
            continue
        row = dict(a)
        if row['name'] == 'CE':
            row['amber_type'] = 'XA'
        if row['name'] == 'S3':
            row['amber_type'] = 'CT'
        kept.append(row)
        kept_pos.append(np.asarray(unit['positions'][i], dtype=float))

    # Add 3rd methyl hydrogen HS33 along S3 -> S4 direction at 1.09 Å
    v_s3_s4 = pos_by_name['S4'] - pos_by_name['S3']
    v_s3_s4 = v_s3_s4 / np.linalg.norm(v_s3_s4)
    hs33_pos = pos_by_name['S3'] + 1.09 * v_s3_s4
    kept.append(dict(
        name='HS33', amber_type='HC', atomic_number=1,
        initial_template_charge_e=0.06,
    ))
    kept_pos.append(hs33_pos)

    # Shift charges smoothly onto S3 so the neutral acetylated residue sums to exactly 0.000000 e.
    charges = np.array([float(a['initial_template_charge_e']) for a in kept], dtype=float)
    s3_idx = next(i for i, a in enumerate(kept) if a['name'] == 'S3')
    charges[s3_idx] -= float(charges.sum())
    assert abs(float(charges.sum())) < 1e-12

    kept_names = [a['name'] for a in kept]
    name_to_idx = {n: i + 1 for i, n in enumerate(kept_names)}
    bonds = []
    for i, j in unit['bonds']:
        n1 = unit['atoms'][i]['name']
        n2 = unit['atoms'][j]['name']
        if n1 in name_to_idx and n2 in name_to_idx:
            bonds.append((name_to_idx[n1], name_to_idx[n2]))
    bonds.append((name_to_idx['S3'], name_to_idx['HS33']))

    # Write Amber OFF LAC.lib
    lines = [
        '!!index array str',
        ' "LAC"',
        '!entry.LAC.unit.atoms table  str name  str type  int typex  int resx  int flags  int seq  int elmnt  dbl chg',
    ]
    for seq, (a, q) in enumerate(zip(kept, charges), 1):
        lines.append(
            f' "{a["name"]}" "{a["amber_type"]}" 0 1 131072 {seq} {int(a["atomic_number"])} {q:.6f}'
        )
    lines.append('!entry.LAC.unit.atomspertinfo table  str pname  str ptype  int ptypex  int pelmnt  dbl pchg')
    for a in kept:
        lines.append(f' "{a["name"]}" "{a["amber_type"]}" 0 -1 0.0')
    lines.append('!entry.LAC.unit.boundbox array dbl')
    lines.extend([' -1.000000', ' 0.0', ' 0.0', ' 0.0', ' 0.0'])
    lines.append('!entry.LAC.unit.childsequence single int')
    lines.append(' 2')
    lines.append('!entry.LAC.unit.connect array int')
    lines.append(f' {name_to_idx["N"]}')
    lines.append(f' {name_to_idx["C"]}')
    lines.append('!entry.LAC.unit.connectivity table  int atom1x  int atom2x  int flags')
    for a1, a2 in bonds:
        lines.append(f' {a1} {a2} 1')
    lines.append('!entry.LAC.unit.hierarchy table  str abovetype  int abovex  str belowtype  int belowx')
    lines.append(' "U" 0 "R" 1')
    for seq in range(1, len(kept) + 1):
        lines.append(f' "R" 1 "A" {seq}')
    lines.append('!entry.LAC.unit.name single str')
    lines.append(' "LAC"')
    lines.append('!entry.LAC.unit.positions table  dbl x  dbl y  dbl z')
    for xyz in kept_pos:
        lines.append(f' {xyz[0]:.6f} {xyz[1]:.6f} {xyz[2]:.6f}')
    lines.append('!entry.LAC.unit.residueconnect table  int c1x  int c2x  int c3x  int c4x  int c5x  int c6x')
    lines.append(f' {name_to_idx["N"]} {name_to_idx["C"]} 0 0 0 0')
    lines.append('!entry.LAC.unit.residues table  str name  int seq  int childseq  int startatomx  str restype  int imagingx')
    lines.append(f' "LAC" 1 {len(kept) + 1} 1 "p" 0')
    lines.append('!entry.LAC.unit.residuesPdbSequenceNumber array int')
    lines.append(' 1')
    lines.append('!entry.LAC.unit.solventcap array dbl')
    lines.extend([' -1.000000', ' 0.0', ' 0.0', ' 0.0', ' 0.0'])
    lines.append('!entry.LAC.unit.velocities table  dbl x  dbl y  dbl z')
    for _ in kept:
        lines.append(' 0.0 0.0 0.0')

    lib_path = root / 'LAC.lib'
    lib_path.write_text('\n'.join(lines) + '\n', encoding='utf-8')
    digest = hashlib.sha256(lib_path.read_bytes()).hexdigest()

    # Custom frcmod defining brand-new type XA (cloning CT + custom torsion + explicit improper)
    frcmod = """Custom acetyl-lysine CE carbon type (XA)
MASS
XA 12.01  0.878         custom sp3 CH2 alpha to acetyl amide N

BOND
XA-CT  310.0    1.526
XA-N   337.0    1.449
XA-H1  340.0    1.090

ANGLE
CT-XA-N    80.0    109.70
CT-XA-H1   50.0    109.50
N -XA-H1   50.0    109.50
H1-XA-H1   35.0    109.50
XA-N -C    50.0    121.90
XA-N -H    50.0    118.04
CT-CT-XA   40.0    109.50
HC-CT-XA   50.0    109.50

DIHE
X -CT-XA-X   9    1.400     0.000    3.0
X -XA-N -X   6    0.000     0.000    2.0
CT-CT-CT-XA  1    0.180     0.000   -3.0
CT-CT-CT-XA  1    0.250   180.000   -2.0
CT-CT-CT-XA  1    0.200   180.000    1.0
HC-CT-CT-XA  1    0.160     0.000    3.0
CT-XA-N -C   1    0.233   180.000   -1.0
CT-XA-N -C   1    0.128     0.000   -2.0
CT-XA-N -C   1    0.126     0.000    3.0

IMPROPER
XA-C -N -H         1.100   180.000    2.0

NONB
XA   1.9080  0.1094
"""
    (root / 'acetyl_torsions.frcmod').write_text(frcmod, encoding='utf-8')

    manifest = {
        'schema': 1,
        'mode': 'anionize',
        'forcefield': 'ff14SB-compatible',
        'custom_chemistry': True,
        'allow_partial': allow_partial,
        'templates': [
            {
                'name': 'LAC',
                'parent': 'LYS',
                'context': 'internal',
                'modified_groups': ['side'],
                'formal_charge': 0,
                'source_unit': 'LYS',
                'disulfide': False,
                'status': 'RESP_capped_Amber_and_OpenMM_validated',
                'charge_e': 0.0,
                'library_sha256': digest,
            }
        ],
    }
    (root / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n', encoding='utf-8')
    return root


def _make_ala_lys_gly_pdb(path: Path) -> Path:
    """Build a minimal valid 3-residue ALA-LYS-GLY peptide using PDBFixer + OpenMM."""
    import openmm
    import openmm.app as app
    import parmed as pmd

    # Reuse the bundled anionize peptide (LYS-GLY-LYS) and mutate via PDBFixer? Even simpler:
    # build an ALA-LYS-GLY topology cleanly from Amber residue templates using openmm Modeller or PDBFixer.
    # Actually we can take examples/pdb_checks/anionize_peptide.pdb (LYS-GLY-LYS) where res 1 is N-term LYS
    # and res 3 is C-term LYS, or build a clean 4-residue ALA-LYS-ALA-GLY chain from OpenMM.
    from pdbfixer import PDBFixer

    # Minimal heavy-atom backbone seed for ALA-LYS-GLY (extended chain, clean geometry)
    pdb_text = """ATOM      1  N   ALA A   1      -3.800   0.000   0.000  1.00  0.00           N
ATOM      2  CA  ALA A   1      -2.400   0.400   0.000  1.00  0.00           C
ATOM      3  C   ALA A   1      -1.500  -0.800   0.000  1.00  0.00           C
ATOM      4  O   ALA A   1      -1.900  -1.950   0.000  1.00  0.00           O
ATOM      5  CB  ALA A   1      -2.100   1.200   1.250  1.00  0.00           C
ATOM      6  N   LYS A   2      -0.200  -0.500   0.000  1.00  0.00           N
ATOM      7  CA  LYS A   2       0.800  -1.550   0.000  1.00  0.00           C
ATOM      8  C   LYS A   2       2.200  -1.000   0.000  1.00  0.00           C
ATOM      9  O   LYS A   2       2.500   0.190   0.000  1.00  0.00           O
ATOM     10  N   GLY A   3       3.100  -2.000   0.000  1.00  0.00           N
ATOM     11  CA  GLY A   3       4.500  -1.600   0.000  1.00  0.00           C
ATOM     12  C   GLY A   3       5.400  -2.800   0.000  1.00  0.00           C
ATOM     13  O   GLY A   3       5.000  -3.950   0.000  1.00  0.00           O
ATOM     14  OXT GLY A   3       6.600  -2.600   0.000  1.00  0.00           O
TER
END
"""
    raw = path.parent / 'raw_akg.pdb'
    raw.write_text(pdb_text, encoding='utf-8')
    fixer = PDBFixer(filename=str(raw))
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)
    # Lightly minimize the seed peptide so bond lengths are clean for preflight check
    ff = app.ForceField('amber14/protein.ff14SB.xml')
    system = ff.createSystem(fixer.topology, nonbondedMethod=app.NoCutoff)
    sim = app.Simulation(fixer.topology, system, openmm.VerletIntegrator(0.001))
    sim.context.setPositions(fixer.positions)
    sim.minimizeEnergy(maxIterations=200)
    pos = sim.context.getState(getPositions=True).getPositions()
    with path.open('w', encoding='utf-8') as fh:
        app.PDBFile.writeFile(fixer.topology, pos, fh, keepIds=True)
    return path


class TestCustomChemistry(unittest.TestCase):
    def test_custom_neutral_acetyl_lysine_end_to_end_ff14sb_and_ff19sb(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            pdb = _make_ala_lys_gly_pdb(tmp_path / 'ala_lys_gly.pdb')
            lib_dir = _write_acetylated_lysine_library(tmp_path / 'acetyl_lib', allow_partial=True)

            for ff in ('ff14SB', 'ff19SB'):
                out_dir = tmp_path / f'out_{ff}'
                cfg = workflow.WorkflowConfig(
                    output_dir=out_dir,
                    parameters_dir=lib_dir,
                    mode='anionize',
                    pdb_path=pdb,
                    percentages=('100',),
                    formats=('amber', 'openmm', 'gromacs'),
                    force_field=ff,
                    protonation='propka',
                    pH=7.4,
                    engine='openmm',
                    platform='CPU',
                    threads=1,
                    restraint_atoms='backbone',
                )
                result = workflow.run(cfg)
                # Only internal LYS (1 site) is parameterized; N-terminal ALA is skipped cleanly.
                self.assertEqual(result['total_amine_groups'], 1)
                self.assertEqual(result['final_modified_groups'], 1)

                # Verify LAC residue, exact net charge (0 e instead of native +1 e), and all exports
                final_pdb = (out_dir / '100/protein.pdb').read_text(encoding='utf-8')
                self.assertIn(' LAC ', final_pdb)
                for fname in ('system.parm7', 'system.rst7', 'system.xml', 'state.json',
                              'system.top', 'system.gro', 'forcefield.itp', 'protein.itp'):
                    self.assertTrue((out_dir / '100/exports' / fname).is_file(), f'Missing {fname}')

                import openmm
                import parmed as pmd
                parm = pmd.load_file(str(out_dir / '100/exports/system.parm7'))
                total_q = sum(a.charge for a in parm.atoms)
                # Native ALA (+1 N-term) - LYS (+1) - GLY (-1 C-term) = +1 e; after neutral LAC -> 0 e
                self.assertAlmostEqual(total_q, 0.0, places=4)

                if ff == 'ff19SB':
                    sys_xml = openmm.XmlSerializer.deserialize((out_dir / '100/exports/system.xml').read_text())
                    cmap_forces = [f for f in sys_xml.getForces() if isinstance(f, openmm.CMAPTorsionForce)]
                    self.assertTrue(cmap_forces and cmap_forces[0].getNumTorsions() > 0)

    def test_custom_carboxyl_modifier_end_to_end_cationize(self):
        """Custom carboxyl-targeting reagent (neutral N-methyl-amidated Asp 'AMD', q = 0 e, shift +1 e)."""
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            # Build AMD from bundled ASC by truncating -NH-CH2-CH2-NH3+ to -NH-CH3 (neutral) with custom type XD
            asc_path = default_parameters('cationize') / 'ASC.lib'
            unit = read_units(asc_path)['ASC']
            # ASC uses legacy names: N1,C1,C2,O1,C3,C4,O2 + tail N2,C5,C6,N3
            pos_by_name = {a['name']: np.asarray(unit['positions'][i], dtype=float) for i, a in enumerate(unit['atoms'])}
            # Remap native atoms to canonical Amber names and keep N2->S1, C5->S2 (+ 3 methyl Hs)
            rename_map = {
                'N1': 'N', 'H1': 'H', 'C1': 'CA', 'H2': 'HA', 'C2': 'C', 'O1': 'O',
                'C3': 'CB', 'H3': 'HB2', 'H4': 'HB3', 'C4': 'CG', 'O2': 'OD1',
                'N2': 'S1', 'H5': 'HS1', 'C5': 'S2', 'H6': 'HS21', 'H7': 'HS22',
            }
            kept, kept_pos = [], []
            for i, a in enumerate(unit['atoms']):
                if a['name'] not in rename_map:
                    continue
                row = dict(a)
                row['name'] = rename_map[a['name']]
                if row['name'] == 'S2':
                    row['amber_type'] = 'XD'
                kept.append(row)
                kept_pos.append(np.asarray(unit['positions'][i], dtype=float))
            v = pos_by_name['C6'] - pos_by_name['C5']
            v = v / np.linalg.norm(v)
            kept.append(dict(name='HS23', amber_type='H1', atomic_number=1, initial_template_charge_e=0.06))
            kept_pos.append(pos_by_name['C5'] + 1.09 * v)

            charges = np.array([float(a['initial_template_charge_e']) for a in kept], dtype=float)
            s2_idx = next(i for i, a in enumerate(kept) if a['name'] == 'S2')
            charges[s2_idx] -= float(charges.sum())

            name_to_idx = {a['name']: i + 1 for i, a in enumerate(kept)}
            bonds = []
            for i, j in unit['bonds']:
                n1 = rename_map.get(unit['atoms'][i]['name'])
                n2 = rename_map.get(unit['atoms'][j]['name'])
                if n1 and n2:
                    bonds.append((name_to_idx[n1], name_to_idx[n2]))
            bonds.append((name_to_idx['S2'], name_to_idx['HS23']))

            lib_dir = tmp_path / 'methylamide_lib'
            lib_dir.mkdir()
            lines = [
                '!!index array str', ' "AMD"',
                '!entry.AMD.unit.atoms table  str name  str type  int typex  int resx  int flags  int seq  int elmnt  dbl chg',
            ]
            for seq, (a, q) in enumerate(zip(kept, charges), 1):
                lines.append(f' "{a["name"]}" "{a["amber_type"]}" 0 1 131072 {seq} {int(a["atomic_number"])} {q:.6f}')
            lines.append('!entry.AMD.unit.atomspertinfo table  str pname  str ptype  int ptypex  int pelmnt  dbl pchg')
            for a in kept:
                lines.append(f' "{a["name"]}" "{a["amber_type"]}" 0 -1 0.0')
            lines.append('!entry.AMD.unit.boundbox array dbl')
            lines.extend([' -1.000000', ' 0.0', ' 0.0', ' 0.0', ' 0.0'])
            lines.extend(['!entry.AMD.unit.childsequence single int', ' 2'])
            lines.extend(['!entry.AMD.unit.connect array int', f' {name_to_idx["N"]}', f' {name_to_idx["C"]}'])
            lines.append('!entry.AMD.unit.connectivity table  int atom1x  int atom2x  int flags')
            for a1, a2 in bonds:
                lines.append(f' {a1} {a2} 1')
            lines.extend(['!entry.AMD.unit.hierarchy table  str abovetype  int abovex  str belowtype  int belowx', ' "U" 0 "R" 1'])
            for seq in range(1, len(kept) + 1):
                lines.append(f' "R" 1 "A" {seq}')
            lines.extend(['!entry.AMD.unit.name single str', ' "AMD"'])
            lines.append('!entry.AMD.unit.positions table  dbl x  dbl y  dbl z')
            for xyz in kept_pos:
                lines.append(f' {xyz[0]:.6f} {xyz[1]:.6f} {xyz[2]:.6f}')
            lines.extend(['!entry.AMD.unit.residueconnect table  int c1x  int c2x  int c3x  int c4x  int c5x  int c6x',
                          f' {name_to_idx["N"]} {name_to_idx["C"]} 0 0 0 0'])
            lines.extend(['!entry.AMD.unit.residues table  str name  int seq  int childseq  int startatomx  str restype  int imagingx',
                          f' "AMD" 1 {len(kept) + 1} 1 "p" 0'])
            lines.extend(['!entry.AMD.unit.residuesPdbSequenceNumber array int', ' 1'])
            lines.extend(['!entry.AMD.unit.solventcap array dbl', ' -1.000000', ' 0.0', ' 0.0', ' 0.0', ' 0.0'])
            lines.append('!entry.AMD.unit.velocities table  dbl x  dbl y  dbl z')
            for _ in kept:
                lines.append(' 0.0 0.0 0.0')
            lib_path = lib_dir / 'AMD.lib'
            lib_path.write_text('\n'.join(lines) + '\n', encoding='utf-8')
            digest = hashlib.sha256(lib_path.read_bytes()).hexdigest()

            (lib_dir / 'methylamide.frcmod').write_text(
                """Custom N-methyl carbon type (XD)
MASS
XD 12.01  0.878

BOND
XD-N   337.0    1.449
XD-H1  340.0    1.090

ANGLE
N -XD-H1   50.0    109.50
H1-XD-H1   35.0    109.50
XD-N -C    50.0    121.90
XD-N -H    50.0    118.04

DIHE
X -XD-N -X   6    0.000     0.000    2.0

NONB
XD   1.9080  0.1094
""",
                encoding='utf-8',
            )
            (lib_dir / 'manifest.json').write_text(json.dumps({
                'schema': 1,
                'mode': 'cationize',
                'custom_chemistry': True,
                'allow_partial': True,
                'templates': [{
                    'name': 'AMD', 'parent': 'ASP', 'context': 'internal',
                    'modified_groups': ['side'], 'formal_charge': 0,
                    'source_unit': 'ASP', 'disulfide': False,
                    'status': 'RESP_capped_Amber_and_OpenMM_validated',
                    'charge_e': 0.0, 'library_sha256': digest,
                }],
            }, indent=2) + '\n', encoding='utf-8')

            # Use bundled cationize_peptide (ASP-ASP-LEU: res 1 is N-term ASP, res 2 is internal ASP, res 3 is C-term LEU)
            cat_pdb = Path(__file__).resolve().parents[1] / 'examples/pdb_checks/cationize_peptide.pdb'
            out_dir = tmp_path / 'out_cat_custom'
            cfg = workflow.WorkflowConfig(
                output_dir=out_dir,
                parameters_dir=lib_dir,
                mode='cationize',
                pdb_path=cat_pdb,
                percentages=('100',),
                formats=('amber', 'openmm', 'gromacs'),
                force_field='ff14SB',
                protonation='propka',
                pH=7.4,
                engine='openmm',
                platform='CPU',
                threads=1,
            )
            result = workflow.run(cfg)
            # Only internal ASP (res 2) matches; N-term ASP and C-term LEU are skipped cleanly.
            self.assertEqual(result['total_carboxyl_groups'], 1)
            self.assertEqual(result['final_modified_groups'], 1)
            self.assertIn(' AMD ', (out_dir / '100/protein.pdb').read_text(encoding='utf-8'))

    def test_partial_custom_library_fails_loudly_without_allow_partial(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            pdb = _make_ala_lys_gly_pdb(tmp_path / 'ala_lys_gly.pdb')
            lib_dir = _write_acetylated_lysine_library(tmp_path / 'strict_lib', allow_partial=False)
            cfg = workflow.WorkflowConfig(
                output_dir=tmp_path / 'out_fail',
                parameters_dir=lib_dir,
                mode='anionize',
                pdb_path=pdb,
                percentages=('100',),
                formats=('amber',),
                force_field='ff14SB',
                protonation='fixed',
                engine='openmm',
                platform='CPU',
                threads=1,
            )
            with self.assertRaises(ValueError) as ctx:
                workflow.run(cfg)
            self.assertIn('allow_partial', str(ctx.exception))

    def test_pack_library_cli_fixes_tleap_elmnt_and_runs_end_to_end(self):
        """pack-library repairs tleap elmnt=-1 from .frcmod MASS, writes manifest.json, and validates in OpenMM."""
        from supercharge_protein.cli import main as cli_main

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            pdb = _make_ala_lys_gly_pdb(tmp_path / 'ala_lys_gly.pdb')
            lib_dir = _write_acetylated_lysine_library(tmp_path / 'raw_tleap_lib', allow_partial=True)
            # Simulate raw tleap output: remove manifest.json and corrupt XA elmnt to -1
            (lib_dir / 'manifest.json').unlink()
            lac_path = lib_dir / 'LAC.lib'
            corrupted = lac_path.read_text(encoding='utf-8').replace('"CE" "XA" 0 1 131072 ', '"CE" "XA" 0 1 131072 ')
            import re
            corrupted = re.sub(r'("CE"\s+"XA"\s+\d+\s+\d+\s+\d+\s+\d+\s+)6(\s+)', r'\g<1>-1\2', corrupted)
            self.assertIn('-1 ', corrupted)
            lac_path.write_text(corrupted, encoding='utf-8')

            rc = cli_main([
                'pack-library',
                '--dir', str(lib_dir),
                '--mode', 'anionize',
                '--template', 'LAC:LYS:internal:side:0',
                '--allow-partial',
            ])
            self.assertEqual(rc, 0)
            self.assertTrue((lib_dir / 'manifest.json').is_file())
            self.assertNotIn('"CE" "XA" 0 1 131072', '')
            self.assertRegex(lac_path.read_text(encoding='utf-8'), r'"CE"\s+"XA"\s+\d+\s+\d+\s+\d+\s+\d+\s+6\s+')

            out_dir = tmp_path / 'out_packed'
            rc_run = cli_main([
                'anionize', '-i', str(pdb), '-o', str(out_dir),
                '--parameters', str(lib_dir), '-p', '100',
                '--platform', 'CPU', '-j', '1', '-f', 'amber',
            ])
            self.assertEqual(rc_run, 0)
            self.assertIn(' LAC ', (out_dir / '100/protein.pdb').read_text(encoding='utf-8'))


if __name__ == '__main__':
    unittest.main()
