"""End-to-end tests for mixed cationization + anionization supercharging."""
from __future__ import annotations

import json
from pathlib import Path
import tempfile
import unittest

import parmed

from supercharge_protein import cli, protonation
from supercharge_protein.resources import default_parameters
from supercharge_protein.topology import inspect_structure
from supercharge_protein.workflow import MixConfig, WorkflowConfig, WorkflowError, run, run_mix

ROOT = Path(__file__).resolve().parents[1]
HSA_PDB = ROOT / 'examples' / 'HSA' / '1n5u_native_ready.pdb'


def _extract_hsa_fragment(start_res: int, end_res: int, output_pdb: Path) -> Path:
    """Extract a contiguous heavy-atom fragment from HSA and cap its C-terminus with OXT."""
    from openmm.app import PDBFile
    from pdbfixer import PDBFixer

    lines = []
    for line in HSA_PDB.read_text(encoding='utf-8').splitlines():
        if line.startswith('ATOM  '):
            resnum = int(line[22:26])
            elem = line[76:78].strip()
            if start_res <= resnum <= end_res and elem != 'H':
                lines.append(line)
    lines.append('TER')
    lines.append('END')
    raw = output_pdb.with_name(output_pdb.stem + '_raw.pdb')
    raw.write_text('\n'.join(lines) + '\n', encoding='utf-8')

    fixer = PDBFixer(filename=str(raw))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    with output_pdb.open('w', encoding='utf-8') as handle:
        PDBFile.writeFile(fixer.topology, fixer.positions, handle, keepIds=True)
    # Restore explicit HIE label if PDBFixer normalized HIS
    text = output_pdb.read_text(encoding='utf-8').replace(' HIS ', ' HIE ')
    output_pdb.write_text(text, encoding='utf-8')
    return output_pdb


class MixedSuperchargeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._tmpdir = tempfile.TemporaryDirectory()
        cls.tmp = Path(cls._tmpdir.name)
        # PHE11-LYS12-ASP13-LEU14-GLY15-GLU16-GLU17-ASN18:
        # 4 carboxyls (ASP13, GLU16, GLU17, ASN18 C-term) + 2 amines (PHE11 N-term, LYS12 side)
        cls.peptide = _extract_hsa_fragment(11, 18, cls.tmp / 'hsa_11_18.pdb')
        # ASP1..ASP13: N-term ASP1 + C-term ASP13 -> tests ASZ collision guard
        cls.asp_asp_peptide = _extract_hsa_fragment(1, 13, cls.tmp / 'hsa_1_13.pdb')
        # ASP1-ALA2-HIE3-LYS4: N-term bivalent ASP1 (-> ASM) + C-term bivalent LYS4 (-> LYM)!
        cls.asp_lys_peptide = _extract_hsa_fragment(1, 4, cls.tmp / 'hsa_1_4.pdb')
        # GLU16-GLU17-ASN18-PHE19-LYS20: N-term bivalent GLU16 (-> GLM) + C-term bivalent LYS20 (-> LYM)!
        cls.glu_lys_peptide = _extract_hsa_fragment(16, 20, cls.tmp / 'hsa_16_20.pdb')

    @classmethod
    def tearDownClass(cls):
        cls._tmpdir.cleanup()

    def test_mix_cationize_first_ff14sb_all_exports_and_propka(self):
        out = self.tmp / 'mix_cat_first'
        rc = cli.main([
            'mix',
            '--pdb', str(self.peptide),
            '--output', str(out),
            '--cationize', '50',
            '--anionize', '50',
            '--order', 'cationize-first',
            '--formats', 'amber', 'openmm', 'gromacs',
            '--force-field', 'ff14SB',
            '--protonation', 'propka',
            '--platform', 'CPU',
            '--threads', '1',
        ])
        self.assertEqual(rc, 0)
        summary = json.loads((out / 'MIX_COMPLETE.json').read_text(encoding='utf-8'))
        self.assertEqual(summary['order'], 'cationize-first')
        self.assertEqual(summary['cationized_groups'], 2)
        self.assertEqual(summary['total_carboxyl_groups'], 4)
        self.assertEqual(summary['anionized_groups'], 1)
        self.assertEqual(summary['total_amine_groups'], 2)
        self.assertEqual(summary['stages'], ['0', 'cat50', 'cat50_ani50'])
        self.assertIn('not mutually orthogonal', summary['scientific_note'])

        # Net charge shift: +2*2 = +4 e in stage 1, then -2*1 = -2 e in stage 2 -> +2 e overall
        self.assertAlmostEqual(summary['stage1_charge_e'] - summary['native_charge_e'], 4.0, places=3)
        self.assertAlmostEqual(summary['final_charge_e'] - summary['stage1_charge_e'], -2.0, places=3)
        self.assertAlmostEqual(summary['final_charge_e'] - summary['native_charge_e'], 2.0, places=3)

        # Both libraries and site order files published at top level
        self.assertTrue((out / 'residue_templates' / 'cationize' / 'manifest.json').is_file())
        self.assertTrue((out / 'residue_templates' / 'anionize' / 'manifest.json').is_file())
        self.assertTrue((out / 'SITE_ORDER_CATIONIZE.csv').is_file())
        self.assertTrue((out / 'SITE_ORDER_ANIONIZE.csv').is_file())

        # Exported Amber topology holds BOTH cationized and anionized residues and JC + ZC force-field types
        final_dir = out / 'cat50_ani50'
        parm = parmed.load_file(
            str(final_dir / 'exports' / 'system.parm7'),
            xyz=str(final_dir / 'exports' / 'system.rst7'),
        )
        res_names = {r.name for r in parm.residues}
        self.assertTrue(res_names & {'ASC', 'GLC'})
        self.assertTrue(res_names & {'LSU', 'PHZ'})
        atom_types_csv = (final_dir / 'exports' / 'ATOM_TYPES.csv').read_text(encoding='utf-8')
        self.assertIn('protein-JC', atom_types_csv)
        self.assertIn('protein-ZC', atom_types_csv)
        self.assertTrue((final_dir / 'exports' / 'system.xml').is_file())
        self.assertTrue((final_dir / 'exports' / 'protein.itp').is_file())

        # PROPKA recognizes BOTH introduced amines (N31) and introduced carboxylates (OCO) in one pass
        propka_dir = self.tmp / 'propka_mixed_audit'
        audit = protonation.audit(parm, propka_dir, pH=7.4, mode='anionize')
        self.assertEqual(len(audit['mapping']['introduced_amines']), 2)
        self.assertEqual(len(audit['mapping']['introduced_carboxylates']), 1)
        self.assertTrue(audit['mapping'].get('has_mixed_modifications'))

        # Resume idempotence on same output directory
        rc_resume = cli.main([
            'mix',
            '--pdb', str(self.peptide),
            '--output', str(out),
            '--cationize', '50',
            '--anionize', '50',
            '--order', 'cationize-first',
            '--formats', 'amber', 'openmm', 'gromacs',
            '--force-field', 'ff14SB',
            '--protonation', 'propka',
            '--platform', 'CPU',
            '--threads', '1',
        ])
        self.assertEqual(rc_resume, 0)

        # Mismatched settings on existing directory must fail cleanly
        rc_mismatch = cli.main([
            'mix',
            '--pdb', str(self.peptide),
            '--output', str(out),
            '--cationize', '50',
            '--anionize', '100',
            '--order', 'cationize-first',
            '--platform', 'CPU',
            '--threads', '1',
        ])
        self.assertEqual(rc_mismatch, 1)

    def test_mix_anionize_first_ff19sb_preserves_cmap(self):
        out = self.tmp / 'mix_ani_first_ff19sb'
        rc = cli.main([
            'mix',
            '--pdb', str(self.peptide),
            '--output', str(out),
            '--cationize', '50',
            '--anionize', '100',
            '--order', 'anionize-first',
            '--formats', 'amber', 'openmm',
            '--force-field', 'ff19SB',
            '--protonation', 'fixed',
            '--platform', 'CPU',
            '--threads', '1',
        ])
        self.assertEqual(rc, 0)
        summary = json.loads((out / 'MIX_COMPLETE.json').read_text(encoding='utf-8'))
        self.assertEqual(summary['order'], 'anionize-first')
        self.assertEqual(summary['anionized_groups'], 2)
        self.assertEqual(summary['cationized_groups'], 2)
        self.assertEqual(summary['stages'], ['0', 'ani100', 'ani100_cat50'])
        self.assertAlmostEqual(summary['stage1_charge_e'] - summary['native_charge_e'], -4.0, places=3)
        self.assertAlmostEqual(summary['final_charge_e'] - summary['stage1_charge_e'], 4.0, places=3)
        self.assertAlmostEqual(summary['final_charge_e'], summary['native_charge_e'], places=3)

        # Verify ff19SB CMAP terms are present in the final mixed OpenMM system
        from openmm import XmlSerializer
        system = XmlSerializer.deserialize((out / 'ani100_cat50' / 'system.xml').read_text(encoding='utf-8'))
        cmap_count = sum(f.getNumTorsions() for f in system.getForces() if type(f).__name__ == 'CMAPTorsionForce')
        self.assertGreater(cmap_count, 0)

    def test_direct_cross_mode_chaining_from_amber_exports(self):
        cat_out = self.tmp / 'chain_cat'
        run(WorkflowConfig(
            output_dir=cat_out,
            parameters_dir=default_parameters('cationize'),
            mode='cationize',
            pdb_path=self.peptide,
            percentages=('50',),
            formats=('amber',),
            protonation='fixed',
            platform='CPU',
            threads=1,
        ))
        ani_out = self.tmp / 'chain_ani'
        ani_res = run(WorkflowConfig(
            output_dir=ani_out,
            parameters_dir=default_parameters('anionize'),
            mode='anionize',
            topology_path=cat_out / '50' / 'exports' / 'system.parm7',
            coordinates_path=cat_out / '50' / 'exports' / 'system.rst7',
            percentages=('50',),
            formats=('amber',),
            protonation='fixed',
            platform='CPU',
            threads=1,
        ))
        self.assertEqual(ani_res['total_amine_groups'], 2)
        self.assertEqual(ani_res['final_modified_groups'], 1)
        parm = parmed.load_file(
            str(ani_out / '50' / 'exports' / 'system.parm7'),
            xyz=str(ani_out / '50' / 'exports' / 'system.rst7'),
        )
        info = inspect_structure(parm, mode='anionize')
        cat_residues = [r for r in info.residues if r.source_mode == 'cationize']
        ani_residues = [r for r in info.residues if r.source_mode == 'anionize']
        self.assertEqual(len(cat_residues), 2)
        self.assertEqual(len(ani_residues), 1)

    def test_asz_three_letter_collision_rejected_cleanly_in_direct_chaining(self):
        # Direct standalone chaining (without mix bivalent exclusion) still guards against
        # simultaneous N-terminal anionized ASZ + C-terminal cationized ASZ.
        ani_order = self.tmp / 'ani_asz.txt'
        ani_order.write_text('A:1:terminal\n', encoding='utf-8')
        cat_order = self.tmp / 'cat_asz.txt'
        cat_order.write_text('A:13:side\n', encoding='utf-8')
        ani_out = self.tmp / 'direct_ani_asz'
        run(WorkflowConfig(
            output_dir=ani_out,
            parameters_dir=default_parameters('anionize'),
            mode='anionize',
            pdb_path=self.asp_asp_peptide,
            percentages=('25',),
            formats=('amber',),
            protonation='fixed',
            platform='CPU',
            threads=1,
            site_order_path=ani_order,
        ))
        with self.assertRaisesRegex(WorkflowError, 'ASZ'):
            run(WorkflowConfig(
                output_dir=self.tmp / 'direct_cat_asz_collision',
                parameters_dir=default_parameters('cationize'),
                mode='cationize',
                topology_path=ani_out / '25' / 'system.xml',
                coordinates_path=ani_out / '25' / 'state.json',
                percentages=('25',),
                formats=('amber',),
                protonation='fixed',
                platform='CPU',
                threads=1,
                site_order_path=cat_order,
            ))

    def test_mix_bivalent_transitions_asm_and_lym_both_directions(self):
        # ASP1-ALA2-HIE3-LYS4 has N-terminal bivalent ASP1 (side + N-term -> ASM)
        # AND C-terminal bivalent LYS4 (C-term + side -> LYM).
        # Test 100% + 100% in BOTH cationize-first (ASX->ASM, LYT->LYM) and anionize-first (ASZ->ASM, LSC->LYM)!
        for order in ('cationize-first', 'anionize-first', 'alternate'):
            out = self.tmp / f'mix_bivalent_asm_lym_{order}'
            result = run_mix(MixConfig(
                output_dir=out,
                cationize_percent='100',
                anionize_percent='100',
                cationize_parameters_dir=default_parameters('cationize'),
                anionize_parameters_dir=default_parameters('anionize'),
                order=order,
                pdb_path=self.asp_lys_peptide,
                force_field='ff19SB' if order == 'alternate' else 'ff14SB',
                formats=('amber', 'openmm', 'gromacs'),
                protonation='propka',
                platform='CPU',
                threads=1,
            ))
            self.assertEqual(result['excluded_bivalent_residues'], [])
            self.assertEqual(result['cationized_groups'], 2)
            self.assertEqual(result['anionized_groups'], 2)
            self.assertTrue((out / 'residue_templates' / 'mixed' / 'ASM.lib').is_file())
            final_dir = out / result['stages'][-1]
            parm = parmed.load_file(
                str(final_dir / 'exports' / 'system.parm7'),
                xyz=str(final_dir / 'exports' / 'system.rst7'),
            )
            self.assertEqual(parm.residues[0].name, 'ASM')
            self.assertEqual(parm.residues[-1].name, 'LYM')
            atom_types_csv = (final_dir / 'exports' / 'ATOM_TYPES.csv').read_text(encoding='utf-8')
            self.assertIn('protein-JC', atom_types_csv)
            self.assertIn('protein-ZC', atom_types_csv)
            # PROPKA recognizes BOTH introduced amines (+1) and BOTH introduced carboxylates (-1) on ASM+LYM
            audit = protonation.audit(parm, self.tmp / f'propka_biv_{order}', pH=7.4, mode='cationize')
            self.assertEqual(len(audit['mapping']['introduced_amines']), 2)
            self.assertEqual(len(audit['mapping']['introduced_carboxylates']), 2)
            self.assertTrue(audit['mapping'].get('has_mixed_modifications'))

    def test_mix_bivalent_transition_glm_and_lym(self):
        # GLU16-GLU17-ASN18-PHE19-LYS20: N-term bivalent GLU16 -> GLM, C-term bivalent LYS20 -> LYM
        out = self.tmp / 'mix_bivalent_glm_lym'
        result = run_mix(MixConfig(
            output_dir=out,
            cationize_percent='100',
            anionize_percent='100',
            cationize_parameters_dir=default_parameters('cationize'),
            anionize_parameters_dir=default_parameters('anionize'),
            order='alternate',
            pdb_path=self.glu_lys_peptide,
            force_field='ff14SB',
            formats=('amber', 'openmm'),
            protonation='propka',
            platform='CPU',
            threads=1,
        ))
        self.assertEqual(result['excluded_bivalent_residues'], [])
        final_dir = out / result['stages'][-1]
        parm = parmed.load_file(
            str(final_dir / 'exports' / 'system.parm7'),
            xyz=str(final_dir / 'exports' / 'system.rst7'),
        )
        self.assertEqual(parm.residues[0].name, 'GLM')
        self.assertEqual(parm.residues[-1].name, 'LYM')

    def test_mix_alternate_ff14sb_propka_exports_and_resume(self):
        out = self.tmp / 'mix_alternate_ff14sb'
        rc = cli.main([
            'mix',
            '--pdb', str(self.peptide),
            '--output', str(out),
            '--cationize', '50',
            '--anionize', '100',
            '--order', 'alternate',
            '--formats', 'amber', 'openmm', 'gromacs',
            '--force-field', 'ff14SB',
            '--protonation', 'propka',
            '--platform', 'CPU',
            '--threads', '1',
        ])
        self.assertEqual(rc, 0)
        summary = json.loads((out / 'MIX_COMPLETE.json').read_text(encoding='utf-8'))
        self.assertEqual(summary['order'], 'alternate')
        self.assertEqual(summary['schedule'], ['cationize', 'anionize', 'cationize', 'anionize'])
        self.assertEqual(summary['cationized_groups'], 2)
        self.assertEqual(summary['anionized_groups'], 2)
        self.assertEqual(summary['stages'], ['0', 'alt_cat50_ani100'])
        self.assertAlmostEqual(summary['final_charge_e'], summary['native_charge_e'], places=3)
        self.assertTrue((out / 'SITE_ORDER_MIX.csv').is_file())
        self.assertTrue((out / 'SITE_ORDER_CATIONIZE.csv').is_file())
        self.assertTrue((out / 'SITE_ORDER_ANIONIZE.csv').is_file())
        final_dir = out / 'alt_cat50_ani100'
        atom_types_csv = (final_dir / 'exports' / 'ATOM_TYPES.csv').read_text(encoding='utf-8')
        self.assertIn('protein-JC', atom_types_csv)
        self.assertIn('protein-ZC', atom_types_csv)
        parm = parmed.load_file(
            str(final_dir / 'exports' / 'system.parm7'),
            xyz=str(final_dir / 'exports' / 'system.rst7'),
        )
        audit = protonation.audit(parm, self.tmp / 'propka_alt_audit', pH=7.4, mode='cationize')
        self.assertEqual(len(audit['mapping']['introduced_amines']), 2)
        self.assertEqual(len(audit['mapping']['introduced_carboxylates']), 2)
        self.assertTrue(audit['mapping'].get('has_mixed_modifications'))

        # Resume idempotence
        rc_resume = cli.main([
            'mix',
            '--pdb', str(self.peptide),
            '--output', str(out),
            '--cationize', '50',
            '--anionize', '100',
            '--order', 'alternate',
            '--formats', 'amber', 'openmm', 'gromacs',
            '--force-field', 'ff14SB',
            '--protonation', 'propka',
            '--platform', 'CPU',
            '--threads', '1',
        ])
        self.assertEqual(rc_resume, 0)

    def test_mix_alternate_ff19sb_preserves_cmap(self):
        out = self.tmp / 'mix_alternate_ff19sb'
        rc = cli.main([
            'mix',
            '--pdb', str(self.peptide),
            '--output', str(out),
            '--cationize', '25',
            '--anionize', '50',
            '--order', 'alternate',
            '--start-with', 'anionize',
            '--formats', 'amber', 'openmm',
            '--force-field', 'ff19SB',
            '--protonation', 'fixed',
            '--platform', 'CPU',
            '--threads', '1',
        ])
        self.assertEqual(rc, 0)
        summary = json.loads((out / 'MIX_COMPLETE.json').read_text(encoding='utf-8'))
        self.assertEqual(summary['start_with'], 'anionize')
        self.assertEqual(summary['schedule'], ['anionize', 'cationize'])
        from openmm import XmlSerializer
        system = XmlSerializer.deserialize((out / 'alt_cat25_ani50' / 'system.xml').read_text(encoding='utf-8'))
        cmap_count = sum(f.getNumTorsions() for f in system.getForces() if type(f).__name__ == 'CMAPTorsionForce')
        self.assertGreater(cmap_count, 0)

    def test_mix_zero_percent_second_stage(self):
        out = self.tmp / 'mix_cat50_ani0'
        result = run_mix(MixConfig(
            output_dir=out,
            cationize_percent='50',
            anionize_percent='0',
            cationize_parameters_dir=default_parameters('cationize'),
            anionize_parameters_dir=default_parameters('anionize'),
            order='cationize-first',
            pdb_path=self.peptide,
            protonation='fixed',
            platform='CPU',
            threads=1,
        ))
        self.assertEqual(result['cationized_groups'], 2)
        self.assertEqual(result['anionized_groups'], 0)
        self.assertEqual(result['stages'], ['0', 'cat50', 'cat50_ani0'])


if __name__ == '__main__':
    unittest.main()
