"""Regression tests for code review findings H1-H2, M1-M6, and L1-L6."""
from __future__ import annotations

import json
import math
import os
from pathlib import Path
import stat
import tempfile
import tomllib
import unittest
import xml.etree.ElementTree as ET

from supercharge_protein import (
    checkpoints,
    cli,
    config as cfg_mod,
    forcefields,
    pack_library,
    resources,
    site_selection,
    topology,
    workflow,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
MIX_PEPTIDE = REPO_ROOT / 'examples' / 'pdb_checks' / 'cationize_peptide.pdb'


class TestReviewFixes(unittest.TestCase):
    def test_h2_heavy_restraints_exclude_newly_grafted_arm_atoms(self):
        """H2: --restraint-atoms heavy anchors unmodified native heavy atoms but leaves new arm atoms free."""
        import parmed
        from supercharge_protein import parameter_assignment

        cat_params = resources.default_parameters('cationize')
        pdb = REPO_ROOT / 'examples' / 'pdb_checks' / 'cationize_peptide.pdb'
        struct, _ = parameter_assignment.parameterize(parmed.load_file(str(pdb)), cat_params, force_field='ff14SB', mode='cationize')
        initial_info = topology.inspect_structure(struct, mode='cationize')
        reference = workflow._native_reference(initial_info, 'heavy')

        cand = next(c for c in initial_info.candidates if c.group == 'side')
        with tempfile.TemporaryDirectory() as td:
            cfg = workflow.WorkflowConfig(
                output_dir=Path(td) / 'out',
                parameters_dir=cat_params,
                pdb_path=pdb,
                mode='cationize',
                restraint_atoms='heavy',
                platform='CPU',
                threads=1,
            )
            mutated, _, _ = workflow._mutate(
                struct, initial_info, cand, cat_params / f"{cand.target_spec['name']}.lib",
                cfg, reference, relax=True, directory=Path(td) / 'min',
            )
        current = topology.inspect_structure(mutated, mode='cationize')

        indices = set(workflow._restraint_indices(current, 'heavy', reference=reference))
        mod_res = current.residues[cand.residue_ordinal - 1]
        # Native heavy atoms of modified residue (e.g. CA, CB) remain restrained
        self.assertIn(mod_res.native_atom_indices['CA'], indices)
        # Newly grafted arm heavy atoms (not in native reference) must NOT be restrained
        new_heavy = [
            idx for name, idx in mod_res.native_atom_indices.items()
            if current.atoms[idx].atomic_number != 1 and f'{mod_res.ordinal}|{name}' not in reference
        ]
        self.assertTrue(new_heavy, 'Expected newly added heavy arm atoms on modified residue')
        for idx in new_heavy:
            self.assertNotIn(idx, indices)

    def test_m1_load_config_rejects_wrong_mode_keys(self):
        """M1: mode-specific keys from another subcommand are rejected instead of silently ignored."""
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            p_cat = td_path / 'bad_cat.toml'
            p_cat.write_text('[input]\ncationize_parameters = "mylib"\n', encoding='utf-8')
            with self.assertRaisesRegex(ValueError, "not valid for 'cationize' mode"):
                cfg_mod.load_config(p_cat, {}, mode='cationize')

            p_mix = td_path / 'bad_mix.toml'
            p_mix.write_text('[output]\npercentages = [25, 50]\n', encoding='utf-8')
            with self.assertRaisesRegex(ValueError, "not valid for 'mix' mode"):
                cfg_mod.load_config(p_mix, {}, mode='mix')

            p_mix_probe = td_path / 'bad_mix_probe.toml'
            p_mix_probe.write_text('[electrostatics]\nprobe_radius_A = 1.5\n', encoding='utf-8')
            with self.assertRaisesRegex(ValueError, "not valid for 'mix' mode"):
                cfg_mod.load_config(p_mix_probe, {}, mode='mix')

    def test_l1_render_config_formats_edge_case_percentages_as_valid_toml(self):
        """L1: percentages like .5 or 05 render into valid TOML."""
        toml_single = cfg_mod.render_config({'percentages': ['.5', '05', '25.0', '100']}, mode='cationize')
        parsed_single = tomllib.loads(toml_single)
        self.assertEqual(parsed_single['output']['percentages'], [0.5, 5, 25, 100])

        toml_mix = cfg_mod.render_config({'cationize': '.5', 'anionize': '05'}, mode='mix')
        parsed_mix = tomllib.loads(toml_mix)
        self.assertEqual(parsed_mix['mix']['cationize'], 0.5)
        self.assertEqual(parsed_mix['mix']['anionize'], 5)

    def test_m2_and_l6_frcmod_scientific_notation_strict_parse_and_override(self):
        """M2 & L6: frcmod parses scientific notation, rejects malformed lines, and overrides duplicate DIHE."""
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            good = td_path / 'a_base.frcmod'
            good.write_text(
                'Test frcmod\n'
                'MASS\n'
                'XC 12.01 0.878\n'
                'ANGL\n'
                'XC-CT-HC   50.0   109.5\n'
                'DIHE\n'
                'XC-CT-CT-HC   1.0   1.5E-01   0.0   3.0\n'
                'IMPR\n'
                'CT-CT-XC-O    1.05E+01   180.0   2.0\n'
                'HBON\n'
                'HW OW 0.0 0.0\n'
                'NONB\n'
                'XC 1.9080 0.1094\n',
                encoding='utf-8',
            )
            parsed = forcefields._parse_frcmod(good)
            self.assertEqual(len(parsed['ANGLE']), 1)
            self.assertAlmostEqual(parsed['DIHE'][0][1], 1.0)
            self.assertAlmostEqual(parsed['DIHE'][0][2], 0.15)
            self.assertAlmostEqual(parsed['IMPROPER'][0][1], 10.5)

            # Malformed DIHE must raise instead of silently dropping
            bad = td_path / 'bad.frcmod'
            bad.write_text('Bad frcmod\nDIHE\nNOT_A_VALID_DIHE_LINE\n', encoding='utf-8')
            with self.assertRaisesRegex(ValueError, 'malformed DIHE entry'):
                forcefields._parse_frcmod(bad)

            # L6: second file overriding same quad (reversed) replaces rather than sums
            override = td_path / 'b_override.frcmod'
            override.write_text(
                'Override\n'
                'DIHE\n'
                'HC-CT-CT-XC   1   0.400   180.0  -1.0\n'
                'HC-CT-CT-XC   1   0.200     0.0   2.0\n',
                encoding='utf-8',
            )
            bundle = {'MASS': [], 'BOND': [], 'ANGLE': [], 'DIHE': [], 'IMPROPER': [], 'NONB': []}
            for p in (good, override):
                part = forcefields._parse_frcmod(p)
                for k in bundle:
                    bundle[k].extend(part[k])
            native_xml = forcefields.data_directory() / forcefields.profile('ff14SB')['xml']
            native = ET.parse(native_xml).getroot()
            root = ET.Element('ForceField')
            forcefields.append_frcmod_xml(root, bundle, native)
            propers = root.findall('./PeriodicTorsionForce/Proper')
            self.assertEqual(len(propers), 1)
            # Must have the 2 terms from override (periodicity 1 and 2), NOT 3 summed terms
            self.assertEqual(propers[0].get('periodicity1'), '1')
            self.assertEqual(propers[0].get('periodicity2'), '2')
            self.assertIsNone(propers[0].get('periodicity3'))

    def test_m3_pack_library_no_verify_status_and_rollback_on_failure(self):
        """M3: --no-verify marks unverified; verify_openmm passes with frcmod and rolls back manifest on failure."""
        cat_dir = resources.default_parameters('cationize')
        lyt_lib = cat_dir / 'LYT.lib'
        cat_frcmod = cat_dir / 'cationize_torsions.frcmod'
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            # 1. --no-verify writes status='unverified'
            lib_noverify = td_path / 'noverify'
            lib_noverify.mkdir()
            (lib_noverify / 'LYT.lib').write_bytes(lyt_lib.read_bytes())
            pack_library.pack_library(
                lib_noverify,
                mode='cationize',
                template_specs=['LYT:LYS:c_terminal:terminal:+2'],
                allow_partial=True,
                verify_openmm=False,
            )
            manifest = json.loads((lib_noverify / 'manifest.json').read_text(encoding='utf-8'))
            self.assertEqual(manifest['templates'][0]['status'], 'unverified')

            # 2. Valid library WITH frcmod passes runtime ff14SB createSystem + bonded coverage check
            lib_ok = td_path / 'valid'
            lib_ok.mkdir()
            (lib_ok / 'LYT.lib').write_bytes(lyt_lib.read_bytes())
            (lib_ok / 'cationize_torsions.frcmod').write_bytes(cat_frcmod.read_bytes())
            report = pack_library.pack_library(
                lib_ok,
                mode='cationize',
                template_specs=['LYT:LYS:c_terminal:terminal:+2'],
                allow_partial=True,
                verify_openmm=True,
            )
            self.assertTrue(report['verified_openmm_ff14sb'])
            manifest_ok = json.loads((lib_ok / 'manifest.json').read_text(encoding='utf-8'))
            self.assertEqual(manifest_ok['templates'][0]['status'], 'RESP_capped_Amber_and_OpenMM_validated')

            # 3. Missing frcmod fails createSystem and rolls back pre-existing manifest.json cleanly
            lib_broken = td_path / 'broken'
            lib_broken.mkdir()
            (lib_broken / 'LYT.lib').write_bytes(lyt_lib.read_bytes())
            prior = '{"sentinel": true}\n'
            (lib_broken / 'manifest.json').write_text(prior, encoding='utf-8')
            with self.assertRaises(Exception):
                pack_library.pack_library(
                    lib_broken,
                    mode='cationize',
                    template_specs=['LYT:LYS:c_terminal:terminal:+2'],
                    allow_partial=True,
                    verify_openmm=True,
                )
            self.assertEqual((lib_broken / 'manifest.json').read_text(encoding='utf-8'), prior)

    def test_m4_amber_bundle_supports_halogens_and_phosphorus(self):
        """M4: amber_bundle resolves F/P/Cl/Br/I without KeyError and raises ValueError on invalid Z."""
        import parmed
        from supercharge_protein import amber_bundle, parameter_assignment

        cat_params = resources.default_parameters('cationize')
        s, sys_ok = parameter_assignment.parameterize(
            parmed.load_file(str(MIX_PEPTIDE)), cat_params, force_field='ff14SB', mode='cationize'
        )
        # Assign F (Z=9) and Cl (Z=17) to two terminal-bonded hydrogens with unique custom types
        h_atoms = [a for a in s.atoms if a.atomic_number == 1 and len(a.bonds) == 1]
        h_atoms[0].atomic_number, h_atoms[0].type, h_atoms[0].mass = 9, 'xf', 19.0
        h_atoms[1].atomic_number, h_atoms[1].type, h_atoms[1].mass = 17, 'xl', 35.45
        with tempfile.TemporaryDirectory() as td:
            out = Path(td)
            amber_bundle.write_bundle(s, sys_ok, out, 'ff14SB')
            rebuild = (out / 'rebuild.in').read_text(encoding='utf-8')
            self.assertIn('"F"', rebuild)
            self.assertIn('"Cl"', rebuild)

        # Invalid Z=0 raises ValueError (not KeyError)
        h_atoms[0].atomic_number = 0
        with tempfile.TemporaryDirectory() as td:
            with self.assertRaisesRegex(ValueError, 'Unsupported atomic number'):
                amber_bundle.write_bundle(s, sys_ok, Path(td), 'ff14SB')

    def test_m5_renumbered_site_order_is_replayable(self):
        """M5: per-chemistry alternate site-order CSVs renumber consecutively from 1 and pass read_site_order."""
        records = [
            dict(step=1, candidate_id='r1:chain=A:pdb=1:group=side', chain='A', residue='1',
                 residue_name='ASP', group='side', score=-5.0, gap_to_next=1.0, tied_sites=1, replayed=False),
            dict(step=3, candidate_id='r4:chain=A:pdb=4:group=side', chain='A', residue='4',
                 residue_name='GLU', group='side', score=-3.0, gap_to_next=0.5, tied_sites=1, replayed=False),
        ]
        csv_text = site_selection.render_site_order(records, mode='cationize', renumber=True)
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / 'SITE_ORDER_CATIONIZE.csv'
            p.write_text(csv_text, encoding='utf-8')
            parsed = site_selection.read_site_order(p)
            self.assertEqual(parsed, ['r1:chain=A:pdb=1:group=side', 'r4:chain=A:pdb=4:group=side'])
            self.assertIn('global_step', csv_text.splitlines()[0])

    def test_m6_cli_mix_resume_restores_saved_platform_threads_and_choices(self):
        """M6: _resolve_platform, _resolve_threads, and _saved_mix_choices read MIX_RUN.json."""
        with tempfile.TemporaryDirectory() as td:
            out = Path(td)
            (out / 'MIX_RUN.json').write_text(
                json.dumps(dict(
                    platform='CUDA', threads=3, force_field='ff19SB', engine='openmm', solver='apbs',
                )),
                encoding='utf-8',
            )
            self.assertEqual(cli._resolve_platform('auto', out), 'CUDA')
            self.assertEqual(cli._resolve_threads('auto', 'CUDA', out), 3)
            self.assertEqual(
                cli._saved_mix_choices(out),
                {'force_field': 'ff19SB', 'engine': 'openmm', 'solver': 'apbs'},
            )

    def test_l2_and_l3_copy_artifact_independent_and_write_json_cleans_tmp(self):
        """L2 & L3: copy_artifact does not share inode; failed write_json leaves no stale .tmp."""
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            src = td_path / 'checkpoint.pdb'
            dst = td_path / 'stage.pdb'
            src.write_text('ORIG\n', encoding='utf-8')
            checkpoints.copy_artifact(src, dst)
            dst.write_text('EDITED\n', encoding='utf-8')
            self.assertEqual(src.read_text(encoding='utf-8'), 'ORIG\n')

            target = td_path / 'REFERENCE.json'
            with self.assertRaises(ValueError):
                checkpoints.write_json(target, {'bad': math.nan})
            self.assertEqual(list(td_path.glob('*.tmp')), [])
            checkpoints.write_json(target, {'ok': 1})
            self.assertEqual(json.loads(target.read_text(encoding='utf-8')), {'ok': 1})
            # File permissions respect umask (not owner-only 0o600)
            umask = os.umask(0o022)
            os.umask(umask)
            expected_mode = 0o666 & ~umask
            self.assertEqual(stat.S_IMODE(target.stat().st_mode), expected_mode)

    def test_h1_and_l4_mix_alternate_resume_checks_full_signature_and_records_mixed_dir(self):
        """H1 & L4: alternate mix rejects modified restraint_k on resume and records mixed_parameters_dir."""
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            out = td_path / 'mix_alt'
            cat_params = resources.default_parameters('cationize')
            ani_params = resources.default_parameters('anionize')
            base_cfg = workflow.MixConfig(
                output_dir=out,
                pdb_path=MIX_PEPTIDE,
                cationize_percent='50',
                anionize_percent='0',
                cationize_parameters_dir=cat_params,
                anionize_parameters_dir=ani_params,
                order='alternate',
                start_with='cationize',
                platform='CPU',
                threads=1,
                formats=('openmm',),
                restraint_kcal_A2=10.0,
            )
            workflow.run_mix(base_cfg)
            # H1: unchanged config resumes cleanly without error
            resumed = workflow.run_mix(base_cfg)
            self.assertEqual(resumed['order'], 'alternate')
            # L4: baseline STEP_COMPLETE.json records mixed_parameters_dir
            bmeta = json.loads((out / 'internal' / 'baseline' / 'STEP_COMPLETE.json').read_text(encoding='utf-8'))
            self.assertIsNotNone(bmeta.get('mixed_parameters_dir'))
            # M5: SITE_ORDER_CATIONIZE.csv is replayable
            cat_so = out / 'SITE_ORDER_CATIONIZE.csv'
            self.assertTrue(cat_so.is_file())
            self.assertTrue(len(site_selection.read_site_order(cat_so)) >= 1)
            # H1: resuming with changed restraint_k MUST fail cleanly
            changed_cfg = workflow.MixConfig(
                output_dir=out,
                pdb_path=MIX_PEPTIDE,
                cationize_percent='50',
                anionize_percent='0',
                cationize_parameters_dir=cat_params,
                anionize_parameters_dir=ani_params,
                order='alternate',
                start_with='cationize',
                platform='CPU',
                threads=1,
                formats=('openmm',),
                restraint_kcal_A2=5.0,
            )
            with self.assertRaisesRegex(workflow.WorkflowError, 'Existing mixed run inputs or settings differ'):
                workflow.run_mix(changed_cfg)


if __name__ == '__main__':
    unittest.main()
