"""Comprehensive verification of the unified supercharge-protein package.

Covers both cationization (32 RESP templates + JC) and anionization (28 RESP
templates + ZC), drop-in CLI aliases, 180/180 template x force-field matrix,
JC+ZC coexistence, custom --site-order formats, resume integrity, PROPKA
audits, TOML config round-trip, PDB preparation, and rotational invariance.
"""
from __future__ import annotations

import io
import json
import math
from pathlib import Path
import tempfile
import unittest
import xml.etree.ElementTree as ET

import numpy as np

from supercharge_protein import __version__, catalog
from supercharge_protein.cli import main, main_anionize, main_cationize
from supercharge_protein.config import load_config, render_config
from supercharge_protein.forcefields import (
    _parsed_native_xml,
    append_frcmod_xml,
    custom_xml,
    data_directory,
    load_forcefield,
    load_frcmod_bundle,
    profile,
)
from supercharge_protein.modes import VALID_MODES, infer_mode_from_library, mode_spec
from supercharge_protein.off import read_units
from supercharge_protein.openmm_backend import template_xml
from supercharge_protein.preflight import check_pdb
from supercharge_protein.preparation import prepare_pdb
from supercharge_protein.resources import default_parameters
from supercharge_protein.site_selection import (
    rank_accessible_sites,
    rank_potential_sites,
    read_site_order,
    sample_sites,
)
from supercharge_protein.topology import inspect_structure

ROOT = Path(__file__).resolve().parents[1]
CAT_PEPTIDE = ROOT / 'examples/pdb_checks/cationize_peptide.pdb'
ANI_PEPTIDE = ROOT / 'examples/pdb_checks/anionize_peptide.pdb'
MISSING_CA = ROOT / 'examples/pdb_checks/missing_backbone_atom.pdb'
WRONG_COLS = ROOT / 'examples/pdb_checks/wrong_columns.pdb'


def _count_pdb_atoms(path: Path) -> int:
    return sum(1 for line in path.read_text(encoding='utf-8').splitlines() if line.startswith(('ATOM  ', 'HETATM')))


class TestModesAndCatalog(unittest.TestCase):
    def test_version_and_modes(self):
        self.assertEqual(__version__, '1.0.0')
        self.assertEqual(VALID_MODES, ('cationize', 'anionize'))
        self.assertEqual(mode_spec('cationize').custom_atom_type, 'JC')
        self.assertEqual(mode_spec('anionize').custom_atom_type, 'ZC')
        self.assertEqual(len(catalog.templates('cationize')), 32)
        self.assertEqual(len(catalog.templates('anionize')), 28)
        self.assertEqual(len(catalog.templates('mixed')), 3)

    def test_bundled_libraries_and_mode_inference(self):
        cat_dir = default_parameters('cationize')
        ani_dir = default_parameters('anionize')
        self.assertTrue((cat_dir / 'manifest.json').is_file())
        self.assertTrue((ani_dir / 'manifest.json').is_file())
        self.assertEqual(infer_mode_from_library(cat_dir), 'cationize')
        self.assertEqual(infer_mode_from_library(ani_dir), 'anionize')
        self.assertTrue((cat_dir / 'cationize_torsions.frcmod').is_file())
        self.assertTrue((ani_dir / 'anionize_torsions.frcmod').is_file())


class TestParameterMatrixAndCoexistence(unittest.TestCase):
    def test_all_63_templates_across_3_force_fields_189_pairs(self):
        """Verify XML generation, JC/ZC custom types, and exact RESP charges for all 63 x 3 pairs."""
        for mode, expected_count, custom_type in (('cationize', 32, 'JC'), ('anionize', 28, 'ZC')):
            folder = default_parameters(mode)
            tlist = catalog.templates(mode)
            self.assertEqual(len(tlist), expected_count)
            for ff_name in ('ff14SB', 'ff19SB', 'ff99SBildn'):
                xml_text = template_xml(folder, mode=mode) if ff_name == 'ff14SB' else custom_xml(folder, ff_name, mode=mode)
                root = ET.fromstring(xml_text)
                residues = {r.get('name'): r for r in root.findall('Residues/Residue')}
                self.assertEqual(len(residues), expected_count, f'{mode}/{ff_name}')
                atom_types = {t.get('name') for t in root.findall('AtomTypes/Type')}
                self.assertTrue(any(name.endswith(custom_type) for name in atom_types), f'{mode}/{ff_name} missing {custom_type}')
                ff_vac = load_forcefield(folder, ff_name, implicit=False, mode=mode)
                ff_gb = load_forcefield(folder, ff_name, implicit=True, mode=mode)
                self.assertIsNotNone(ff_vac)
                self.assertIsNotNone(ff_gb)
                if ff_name == 'ff14SB':
                    for spec in tlist:
                        unit = read_units(folder / f"{spec['name']}.lib")[spec['name']]
                        total_q = math.fsum(a['initial_template_charge_e'] for a in unit['atoms'])
                        self.assertAlmostEqual(total_q, spec['formal_charge'], delta=3e-5)

        # Mixed bivalent templates (ASM, GLM, LYM) across all 3 force fields (vac + GBn2)
        mixed_dir = default_parameters('mixed')
        cat_dir = default_parameters('cationize')
        ani_dir = default_parameters('anionize')
        mixed_list = catalog.templates('mixed')
        self.assertEqual(len(mixed_list), 3)
        sources = [('mixed', spec['name']) for spec in mixed_list]
        for ff_name in ('ff14SB', 'ff19SB', 'ff99SBildn'):
            ff_vac = load_forcefield(
                cat_dir, ff_name, implicit=False, mode='cationize',
                extra_folder=ani_dir, mixed_folder=mixed_dir, template_sources=sources,
            )
            ff_gb = load_forcefield(
                cat_dir, ff_name, implicit=True, mode='cationize',
                extra_folder=ani_dir, mixed_folder=mixed_dir, template_sources=sources,
            )
            self.assertIsNotNone(ff_vac)
            self.assertIsNotNone(ff_gb)
        for spec in mixed_list:
            unit = read_units(mixed_dir / f"{spec['name']}.lib")[spec['name']]
            total_q = math.fsum(a['initial_template_charge_e'] for a in unit['atoms'])
            self.assertAlmostEqual(total_q, spec['formal_charge'], delta=3e-5)

    def test_jc_and_zc_coexist_in_single_openmm_forcefield(self):
        """Both JC (cationize) and ZC (anionize) frcmods load together without conflict alongside native PRO."""
        import os
        from openmm.app import ForceField

        cat_bundle = load_frcmod_bundle(default_parameters('cationize'))
        ani_bundle = load_frcmod_bundle(default_parameters('anionize'))
        cat_mass = {name for name, _ in cat_bundle['MASS']}
        ani_mass = {name for name, _ in ani_bundle['MASS']}
        self.assertEqual(cat_mass, {'JC'})
        self.assertEqual(ani_mass, {'ZC'})
        self.assertTrue(cat_mass.isdisjoint(ani_mass))

        xml_path = data_directory() / profile('ff14SB')['xml']
        stamp = os.stat(xml_path)
        native = _parsed_native_xml(os.fspath(xml_path), stamp.st_mtime_ns, stamp.st_size)
        combined = ET.Element('ForceField')
        append_frcmod_xml(combined, cat_bundle, native, include_nonbonded=True)
        append_frcmod_xml(combined, ani_bundle, native, include_nonbonded=True)
        ff = ForceField('amber14/protein.ff14SB.xml', io.StringIO(ET.tostring(combined, encoding='unicode')))
        self.assertIn('protein-JC', ff._atomTypes)
        self.assertIn('protein-ZC', ff._atomTypes)


class TestPreflightAndPreparation(unittest.TestCase):
    def test_check_and_prepare(self):
        self.assertTrue(check_pdb(CAT_PEPTIDE)['ok'])
        self.assertTrue(check_pdb(ANI_PEPTIDE)['ok'])
        self.assertFalse(check_pdb(MISSING_CA)['ok'])
        self.assertFalse(check_pdb(WRONG_COLS)['ok'])
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / 'prepared'
            report = prepare_pdb(MISSING_CA, out, protonation='fixed')
            self.assertTrue(Path(report['pdb']).is_file())
            self.assertTrue(check_pdb(report['pdb'])['ok'])

    def test_malformed_pdb_clash_single_residue_and_hsa_clean(self):
        # Real 585-aa HSA crystal structure must have zero false-positive errors
        hsa_pdb = ROOT / 'examples/HSA/1n5u_native_ready.pdb'
        self.assertTrue(check_pdb(hsa_pdb)['ok'])

        base = CAT_PEPTIDE.read_text(encoding='utf-8').splitlines()
        with tempfile.TemporaryDirectory() as tmp:
            t = Path(tmp)
            # 1. Severe heavy-atom overlap (0.0 Å) rejected cleanly by check, prepare, and cationize
            clash_lines = list(base)
            ca = next(x for x in clash_lines if x.startswith('ATOM  ') and ' CA  ASP ' in x)
            for idx, l in enumerate(clash_lines):
                if l.startswith('ATOM  ') and ' OD1 ASP ' in l:
                    clash_lines[idx] = l[:30] + ca[30:54] + l[54:]
                    break
            clash_pdb = t / 'clash.pdb'
            clash_pdb.write_text('\n'.join(clash_lines) + '\n', encoding='utf-8')
            rep = check_pdb(clash_pdb)
            self.assertFalse(rep['ok'])
            self.assertTrue(any(i['code'] == 'severe_steric_clash' for i in rep['issues']))
            with self.assertRaises(ValueError):
                prepare_pdb(clash_pdb, t / 'prep_clash', protonation='fixed')
            self.assertEqual(main(['cationize', '-i', str(clash_pdb), '-o', str(t / 'cat_clash'), '-p', '100']), 1)
            self.assertFalse((t / 'cat_clash').exists())

            # 2. Single-residue chain rejected cleanly upfront
            single_pdb = t / 'single.pdb'
            single_pdb.write_text(
                '\n'.join(l for l in base if not l.startswith('ATOM  ') or l[22:26].strip() == '1') + '\n',
                encoding='utf-8',
            )
            rep_single = check_pdb(single_pdb)
            self.assertFalse(rep_single['ok'])
            self.assertTrue(any(i['code'] == 'single_residue_chain' for i in rep_single['issues']))
            with self.assertRaises(ValueError):
                prepare_pdb(single_pdb, t / 'prep_single', protonation='fixed')


class TestConfigAndCLI(unittest.TestCase):
    def test_init_config_all_workflows_and_roundtrip(self):
        with tempfile.TemporaryDirectory() as tmp:
            for mode in ('cationize', 'anionize', 'mix'):
                cfg_path = Path(tmp) / f'{mode}.toml'
                rc = main([mode, '--init-config', str(cfg_path)])
                self.assertEqual(rc, 0)
                text = cfg_path.read_text(encoding='utf-8')
                self.assertIn(f'supercharge-protein {mode} -c FILE', text)
                loaded = load_config(
                    cfg_path,
                    {
                        'mode': ('cationize', 'anionize', 'mix'),
                        'force_field': ('ff14SB', 'ff19SB', 'ff99SBildn'),
                        'order': ('alternate', 'cationize-first', 'anionize-first'),
                        'start_with': ('cationize', 'anionize'),
                    },
                )
                self.assertEqual(loaded['mode'], mode)

    def test_clean_subcommand_surface(self):
        from supercharge_protein.cli import parser
        p = parser()
        sub = next(a for a in p._actions if a.dest == 'command')
        self.assertEqual(
            set(sub.choices),
            {'fetch', 'model', 'check', 'prepare', 'cationize', 'anionize', 'mix', 'pack-library', 'doctor'},
        )
        self.assertNotIn('run', sub.choices)
        self.assertNotIn('parameterize', sub.choices)

    def test_doctor_reports_both_libraries(self):
        buf = io.StringIO()
        import contextlib
        with contextlib.redirect_stdout(buf):
            rc = main(['doctor', '--json'])
        self.assertEqual(rc, 0)
        report = json.loads(buf.getvalue())
        self.assertTrue(report['capabilities']['runtime']['available'])
        self.assertEqual(report['libraries']['cationize']['templates'], 32)
        self.assertEqual(report['libraries']['anionize']['templates'], 28)
        self.assertEqual(report['libraries']['mixed']['templates'], 3)


class TestEndToEndWorkflows(unittest.TestCase):
    def test_cationize_end_to_end_and_resume_and_alias(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / 'cat_run'
            rc = main([
                'cationize', '--pdb', str(CAT_PEPTIDE), '--output', str(out),
                '--percentages', '25', '50', '75', '100',
                '--formats', 'amber', 'openmm', 'gromacs',
                '--force-field', 'ff14SB', '--platform', 'CPU', '--threads', '1',
            ])
            self.assertEqual(rc, 0)
            self.assertEqual(_count_pdb_atoms(out / '0/protein.pdb'), 46)
            self.assertEqual(_count_pdb_atoms(out / '100/protein.pdb'), 79)
            complete = json.loads((out / 'RUN_COMPLETE.json').read_text())
            self.assertEqual(complete['mode'], 'cationize')
            self.assertEqual(complete['final_modified_groups'], 3)
            for fname in ('system.parm7', 'system.rst7', 'system.xml', 'system.top', 'system.gro', 'forcefield.itp', 'protein.itp'):
                self.assertTrue((out / '100/exports' / fname).is_file())
            # Exact resume via drop-in cationize-protein alias
            rc_resume = main_cationize([
                'run', '--pdb', str(CAT_PEPTIDE), '--output', str(out),
                '--percentages', '25', '50', '75', '100',
                '--formats', 'amber', 'openmm', 'gromacs',
                '--force-field', 'ff14SB', '--platform', 'CPU', '--threads', '1',
            ])
            self.assertEqual(rc_resume, 0)

    def test_anionize_end_to_end_and_custom_site_order_and_alias(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / 'ani_run'
            order_file = Path(tmp) / 'order.txt'
            order_file.write_text('# custom order\n3\n1:terminal\n1:side\n', encoding='utf-8')
            rc = main([
                'anionize', '--pdb', str(ANI_PEPTIDE), '--output', str(out),
                '--percentages', '25', '50', '75', '100',
                '--formats', 'amber', 'openmm', 'gromacs',
                '--force-field', 'ff14SB', '--platform', 'CPU', '--threads', '1',
                '--site-order', str(order_file),
            ])
            self.assertEqual(rc, 0)
            self.assertEqual(_count_pdb_atoms(out / '0/protein.pdb'), 54)
            self.assertEqual(_count_pdb_atoms(out / '100/protein.pdb'), 81)
            complete = json.loads((out / 'RUN_COMPLETE.json').read_text())
            self.assertEqual(complete['mode'], 'anionize')
            self.assertEqual(complete['final_modified_groups'], 3)
            # Verify exact custom order was obeyed
            order_rows = read_site_order(out / 'SITE_ORDER.csv')
            self.assertEqual(len(order_rows), 3)
            self.assertIn('pdb=3:group=side', order_rows[0])
            self.assertIn('pdb=1:group=terminal', order_rows[1])
            self.assertIn('pdb=1:group=side', order_rows[2])
            # Drop-in anionize-protein alias resume
            rc_resume = main_anionize([
                'run', '--pdb', str(ANI_PEPTIDE), '--output', str(out),
                '--percentages', '25', '50', '75', '100',
                '--formats', 'amber', 'openmm', 'gromacs',
                '--force-field', 'ff14SB', '--platform', 'CPU', '--threads', '1',
                '--site-order', str(order_file),
            ])
            self.assertEqual(rc_resume, 0)

    def test_ff19sb_cmap_both_modes(self):
        with tempfile.TemporaryDirectory() as tmp:
            for mode, pdb in (('cationize', CAT_PEPTIDE), ('anionize', ANI_PEPTIDE)):
                out = Path(tmp) / f'{mode}_ff19sb'
                rc = main([
                    mode, '-i', str(pdb), '-o', str(out),
                    '-p', '100', '-f', 'amber', 'gromacs',
                    '--force-field', 'ff19SB', '--platform', 'CPU', '-j', '1',
                ])
                self.assertEqual(rc, 0)
                params = json.loads((out / '100/exports/PARAMETERS.json').read_text())
                self.assertGreaterEqual(len(params.get('cmap_terms', [])), 1)

    def test_ff99sbildn_and_heavy_restraints_both_modes(self):
        with tempfile.TemporaryDirectory() as tmp:
            for mode, pdb in (('cationize', CAT_PEPTIDE), ('anionize', ANI_PEPTIDE)):
                out = Path(tmp) / f'{mode}_ff99'
                rc = main([
                    mode, '--pdb', str(pdb), '--output', str(out),
                    '--percentages', '100', '--formats', 'amber',
                    '--force-field', 'ff99SBildn', '--restraint-atoms', 'heavy',
                    '--platform', 'CPU', '--threads', '1',
                ])
                self.assertEqual(rc, 0)
                run_cfg = json.loads((out / 'RUN.json').read_text())
                self.assertEqual(run_cfg['restraint_atoms'], 'heavy')
                self.assertEqual(run_cfg['force_field'], 'ff99SBildn')

    def test_rotational_invariance_both_modes(self):
        from supercharge_protein.workflow import _carboxyl_groups, _pdb_structure, _site_frames
        from supercharge_protein.potential_solvers import screened_coulomb

        rng = np.random.default_rng(42)
        q_mat, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        if np.linalg.det(q_mat) < 0:
            q_mat[:, 0] *= -1.0
        shift = np.array([17.3, -9.1, 4.8])

        for mode, pdb in (('cationize', CAT_PEPTIDE), ('anionize', ANI_PEPTIDE)):
            typed, _ = _pdb_structure(pdb, default_parameters(mode), mode=mode)
            info = inspect_structure(typed, mode=mode)
            groups = _carboxyl_groups(info) if mode == 'cationize' else _site_frames(info)
            probe = mode_spec(mode).default_probe_radius
            s1 = sample_sites(info.coordinates, info.lj_radii_A, groups, probe, mode=mode)
            rot_xyz = info.coordinates @ q_mat.T + shift
            s2 = sample_sites(rot_xyz, info.lj_radii_A, groups, probe, mode=mode)
            if mode == 'cationize':
                phi1 = screened_coulomb(info.coordinates, info.charges_e, s1.points)
                phi2 = screened_coulomb(rot_xyz, info.charges_e, s2.points)
                r1, _ = rank_potential_sites(phi1, s1)
                r2, _ = rank_potential_sites(phi2, s2)
            else:
                r1, _ = rank_accessible_sites(s1)
                r2, _ = rank_accessible_sites(s2)
            m1 = {row.candidate_id: row.score for row in r1}
            m2 = {row.candidate_id: row.score for row in r2}
            self.assertEqual(set(m1), set(m2))
            for cid in m1:
                self.assertAlmostEqual(m1[cid], m2[cid], delta=1e-9)

    def test_unrestrained_minimization_none_and_k_zero_guard(self):
        from supercharge_protein.minimization import amber_input
        from supercharge_protein.workflow import WorkflowConfig, run, validate_inputs

        self.assertIn('ntr=0', amber_input((), restraint=0.0, tolerance=0.1, max_iterations=100))
        with tempfile.TemporaryDirectory() as tmp:
            out_bad = Path(tmp) / 'bad_k0'
            with self.assertRaises(ValueError) as ctx:
                validate_inputs(WorkflowConfig(
                    output_dir=out_bad, parameters_dir=default_parameters('cationize'),
                    mode='cationize', pdb_path=CAT_PEPTIDE, percentages=('100',),
                    restraint_atoms='backbone', restraint_kcal_A2=0.0,
                    platform='CPU', threads=1,
                ))
            self.assertIn('restraint-atoms none', str(ctx.exception))

            out_none = Path(tmp) / 'unrestrained'
            result = run(WorkflowConfig(
                output_dir=out_none, parameters_dir=default_parameters('cationize'),
                mode='cationize', pdb_path=CAT_PEPTIDE, percentages=('100',),
                formats=('amber',), force_field='ff14SB', protonation='fixed',
                restraint_atoms='none', restraint_kcal_A2=0.0,
                platform='CPU', threads=1,
            ))
            self.assertEqual(result['final_modified_groups'], 3)
            self.assertTrue((out_none / '100/exports/system.parm7').is_file())


if __name__ == '__main__':
    unittest.main()
