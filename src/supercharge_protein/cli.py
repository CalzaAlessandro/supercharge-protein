"""Unified command-line interface for supercharge-protein (+ cationize-protein / anionize-protein aliases)."""
from __future__ import annotations

import argparse
import json
import logging
import os
from pathlib import Path
import sys

from .electrostatics import APBSConfig
from .modes import VALID_MODES, mode_spec, normalize_mode
from .resources import default_parameters
from .workflow import MixConfig, WorkflowConfig, run, run_mix

LOG = logging.getLogger(__name__)
_CHOICES = {
    'mode': VALID_MODES,
    'engine': ('openmm', 'amber', 'sander', 'pmemd'),
    'solver': ('coulomb', 'apbs', 'pbsa'),
    'force_field': ('ff14SB', 'ff19SB', 'ff99SBildn'),
    'order': ('alternate', 'cationize-first', 'anionize-first'),
    'start_with': ('cationize', 'anionize'),
}


class _HelpFormatter(argparse.ArgumentDefaultsHelpFormatter, argparse.RawDescriptionHelpFormatter):
    """Preserve formatted Examples epilogs while showing argument defaults."""


def _parse_threads(value):
    text = str(value).strip()
    if text.casefold() == 'auto':
        return 'auto'
    try:
        parsed = int(text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(
            f"invalid thread count {value!r}; expected 'auto' or a positive integer"
        ) from exc
    if parsed < 1:
        raise argparse.ArgumentTypeError(f'thread count must be at least 1, got {parsed}')
    return parsed


def _project_root(settings):
    configured = settings.get('project_root')
    if configured:
        return Path(configured)
    candidate = Path(__file__).resolve().parents[2]
    if (candidate / 'pyproject.toml').is_file():
        return candidate
    return Path.cwd()


def _add_single_mode_arguments(execute, *, fixed_mode: str):
    io_group = execute.add_argument_group('Inputs and outputs')
    source = io_group.add_mutually_exclusive_group()
    source.add_argument('-i', '--pdb', type=Path,
                        help='Native PDB with complete heavy atoms and explicit histidine states (HID/HIE/HIP)')
    source.add_argument('--topology', type=Path,
                        help='Prepared protein-only topology: Amber (.parm7/.prmtop), GROMACS (.top), CHARMM (.psf) or OpenMM (.xml)')
    io_group.add_argument('--coordinates', type=Path,
                          help='Coordinates matching --topology (.rst7/.inpcrd, .gro, .crd/.pdb or state.json)')
    io_group.add_argument('-o', '--output', type=Path,
                          help='New output directory, or an existing verified run directory to resume')
    io_group.add_argument('-p', '--percentages', nargs='+', default=['25', '50', '75', '100'],
                          help='Cumulative modification levels (0%% baseline is always exported)')
    io_group.add_argument('-f', '--formats', nargs='+', choices=['amber', 'openmm', 'gromacs'], default=['amber'],
                          help='Physical parameter export formats (PDB + OpenMM XML/JSON checkpoints are always saved)')
    io_group.add_argument('--parameters', type=Path, default=None,
                          help=f'Custom {fixed_mode} residue library directory (.lib + manifest.json + .frcmod); omit for bundled library')

    core_group = execute.add_argument_group('Core scientific settings')
    execute.set_defaults(mode=fixed_mode)
    core_group.add_argument('--force-field', choices=_CHOICES['force_field'],
                            help='Protein force field: ff14SB (default), ff19SB (with CMAP), or ff99SBildn')
    core_group.add_argument('--protonation', choices=['propka', 'fixed'], default='propka',
                            help='Native protonation audit at baseline and every step')
    core_group.add_argument('--ph', type=float, default=7.4,
                            help='PROPKA pH; introduced charged groups remain fixed (+1 ammonium / -1 carboxylate)')
    core_group.add_argument('--engine', choices=_CHOICES['engine'],
                            help='Energy minimization engine: openmm (default), amber, sander, or pmemd')
    core_group.add_argument('--restraint-atoms', choices=['backbone', 'heavy', 'none'], default='backbone',
                            help='Harmonic restraints during minimization: backbone (default, MD), heavy (docking), or none (unrestrained)')
    if fixed_mode == 'cationize':
        core_group.add_argument('--solver', choices=_CHOICES['solver'],
                                help='Electrostatic potential solver: coulomb (default, built-in), apbs, or pbsa')
    else:
        execute.set_defaults(solver='coulomb')

    perf_group = execute.add_argument_group('Performance and site selection')
    perf_group.add_argument('--platform', choices=['auto', 'CPU', 'CUDA', 'OpenCL', 'Reference'], default='auto',
                            help='OpenMM platform (auto selects CUDA -> OpenCL -> CPU)')
    perf_group.add_argument('-j', '--threads', type=_parse_threads, default='auto',
                            help='OpenMM CPU threads (auto uses up to 8 cores on CPU, or 1 alongside GPU)')
    perf_group.add_argument('--rerank-each-step', action=argparse.BooleanOptionalAction, default=False,
                            help='Re-rank remaining sites on the minimized structure after every step instead of planning upfront')
    perf_group.add_argument('--site-order', type=Path,
                            help='Follow a custom modification order file (e.g. A:42 / A:1:terminal, CSV, or saved SITE_ORDER.csv)')
    perf_group.add_argument('--export-every-step', action=argparse.BooleanOptionalAction, default=False,
                            help='Export and round-trip validate every individual step, not only requested percentages')
    perf_group.add_argument('-v', '--verbose', action='store_true', help='Enable debug logging')

    cfg_group = execute.add_argument_group('Configuration file (TOML)')
    cfg_group.add_argument('-c', '--config', type=Path, help='Load run settings from a TOML file (CLI flags override it)')
    cfg_group.add_argument('--init-config', type=Path, metavar='PATH', help='Write an annotated TOML template to PATH and exit')
    cfg_group.add_argument('--write-config', type=Path, metavar='PATH', help='Save resolved settings of this run to PATH')

    adv_group = execute.add_argument_group('Advanced physics, ranking, and minimization options')
    adv_group.add_argument('--probe-radius', type=float, default=None,
                           help='Probe radius in Å (default: 1.369 Å for cationize, 1.4 Å for anionize)')
    adv_group.add_argument('--sampling-spacing', type=float, default=1.0,
                           help='Candidate sampling lattice spacing inside sampling spheres, in Å')
    adv_group.add_argument('--sphere-radius', type=float, default=5.0,
                           help='Candidate sampling sphere radius around target groups, in Å')
    if fixed_mode == 'cationize':
        adv_group.add_argument('--temperature', type=float, default=298.0, help='Electrostatic temperature, in K')
        adv_group.add_argument('--solvent-dielectric', type=float, default=78.5, help='Solvent relative permittivity')
        adv_group.add_argument('--salt', type=float, default=0.15, help='Symmetric monovalent salt concentration, in M')
        adv_group.add_argument('--solute-dielectric', type=float, default=2.0, help='PB solute dielectric (apbs/pbsa only)')
        adv_group.add_argument('--pb-ion-radius', type=float, default=2.0, help='PB electrolyte ion exclusion radius, in Å')
        adv_group.add_argument('--pb-spacing', type=float, default=0.75, help='Maximum PB fine-grid spacing, in Å (apbs/pbsa only)')
        adv_group.add_argument('--apbs', help='Explicit APBS executable path or name')
        adv_group.add_argument('--pbsa', help='Explicit Amber PBSA executable path or name')
        adv_group.add_argument('--pbsa-nonlinear', action=argparse.BooleanOptionalAction, default=False,
                               help='PBSA only: solve nonlinear PB instead of linear ICCG')
        adv_group.add_argument('--keep-maps', action=argparse.BooleanOptionalAction, default=False,
                               help='Retain per-step APBS/PBSA DX electrostatic potential maps')
    else:
        execute.set_defaults(
            temperature=298.0, solvent_dielectric=78.5, salt=0.15, solute_dielectric=2.0,
            pb_ion_radius=2.0, pb_spacing=0.75, apbs=None, pbsa=None, pbsa_nonlinear=False, keep_maps=False,
        )
    adv_group.add_argument('--engine-executable', help='Explicit path to serial Amber sander or pmemd executable')
    adv_group.add_argument('--restraint-k', type=float, default=10.0,
                           help='Harmonic position restraint force constant, in kcal/(mol Å²)')
    adv_group.add_argument('--min-tolerance', type=float, default=0.1,
                           help='Minimization RMS force tolerance, in kcal/(mol Å)')
    adv_group.add_argument('--min-steps', type=int, default=20000,
                           help='Maximum minimization iterations')
    adv_group.add_argument('--beam-width', type=int, default=8,
                           help='Steric rotamer beam-search width')


def _add_mix_arguments(mix):
    io_group = mix.add_argument_group('Inputs and outputs')
    source = io_group.add_mutually_exclusive_group()
    source.add_argument('-i', '--pdb', type=Path,
                        help='Native PDB with complete heavy atoms and explicit histidine states (HID/HIE/HIP)')
    source.add_argument('--topology', type=Path,
                        help='Prepared protein-only topology (.parm7/.prmtop, .top, .psf or .xml)')
    io_group.add_argument('--coordinates', type=Path,
                          help='Coordinates matching --topology, required with --topology')
    io_group.add_argument('-o', '--output', type=Path,
                          help='New output directory, or an existing verified mixed run directory to resume')
    io_group.add_argument('--cationize', type=str, default=None, metavar='PCT',
                          help='Target percentage of eligible carboxyl groups to cationize (0..100)')
    io_group.add_argument('--anionize', type=str, default=None, metavar='PCT',
                          help='Target percentage of eligible amine groups to anionize (0..100)')
    io_group.add_argument('--order', choices=_CHOICES['order'], default='alternate',
                          help='Modification schedule: alternate (balanced step-by-step), cationize-first, or anionize-first')
    io_group.add_argument('--start-with', choices=_CHOICES['start_with'], default='cationize',
                          help='First chemistry when --order alternate is selected (ranks step 1 on native structure)')
    io_group.add_argument('-f', '--formats', nargs='+', choices=['amber', 'openmm', 'gromacs'], default=['amber'],
                          help='Physical parameter export formats (PDB + OpenMM XML/JSON checkpoints are always saved)')
    io_group.add_argument('--cationize-parameters', type=Path, default=None,
                          help='Custom cationize residue library directory; omit for bundled library')
    io_group.add_argument('--anionize-parameters', type=Path, default=None,
                          help='Custom anionize residue library directory; omit for bundled library')
    io_group.add_argument('--mixed-parameters', type=Path, default=None,
                          help='Custom mixed bivalent residue library directory; omit for bundled library')

    core_group = mix.add_argument_group('Core scientific settings')
    core_group.add_argument('--force-field', choices=_CHOICES['force_field'],
                            help='Protein force field: ff14SB (default), ff19SB (with CMAP), or ff99SBildn')
    core_group.add_argument('--protonation', choices=['propka', 'fixed'], default='propka',
                            help='Native protonation audit (introduced +1 ammonium and -1 carboxylate remain fixed)')
    core_group.add_argument('--ph', type=float, default=7.4, help='PROPKA pH')
    core_group.add_argument('--engine', choices=_CHOICES['engine'],
                            help='Energy minimization engine: openmm (default), amber, sander, or pmemd')
    core_group.add_argument('--restraint-atoms', choices=['backbone', 'heavy', 'none'], default='backbone',
                            help='Harmonic restraints during minimization: backbone (default, MD), heavy (docking), or none (unrestrained)')
    core_group.add_argument('--solver', choices=_CHOICES['solver'],
                            help='Electrostatic potential solver for cationization steps: coulomb (default), apbs, or pbsa')

    perf_group = mix.add_argument_group('Performance and site selection')
    perf_group.add_argument('--platform', choices=['auto', 'CPU', 'CUDA', 'OpenCL', 'Reference'], default='auto',
                            help='OpenMM platform (auto selects CUDA -> OpenCL -> CPU)')
    perf_group.add_argument('-j', '--threads', type=_parse_threads, default='auto',
                            help='OpenMM CPU threads (auto uses up to 8 cores on CPU, or 1 alongside GPU)')
    perf_group.add_argument('--rerank-each-step', action=argparse.BooleanOptionalAction, default=False,
                            help='For sequential orders, re-rank on the minimized structure at every step (always on for alternate)')
    perf_group.add_argument('--cationize-site-order', type=Path, default=None,
                            help='Optional custom site order file for cationization steps')
    perf_group.add_argument('--anionize-site-order', type=Path, default=None,
                            help='Optional custom site order file for anionization steps')
    perf_group.add_argument('--export-every-step', action=argparse.BooleanOptionalAction, default=False,
                            help='Export and round-trip validate every individual step')
    perf_group.add_argument('-v', '--verbose', action='store_true', help='Enable debug logging')

    cfg_group = mix.add_argument_group('Configuration file (TOML)')
    cfg_group.add_argument('-c', '--config', type=Path, help='Load mixed run settings from a TOML file (CLI flags override it)')
    cfg_group.add_argument('--init-config', type=Path, metavar='PATH', help='Write an annotated mixed TOML template to PATH and exit')
    cfg_group.add_argument('--write-config', type=Path, metavar='PATH', help='Save resolved settings of this run to PATH')

    adv_group = mix.add_argument_group('Advanced physics, ranking, and minimization options')
    adv_group.add_argument('--cationize-probe-radius', type=float, default=None,
                           help='Probe radius for cationization steps, in Å (default: 1.369 Å)')
    adv_group.add_argument('--anionize-probe-radius', type=float, default=None,
                           help='Probe radius for anionization steps, in Å (default: 1.4 Å)')
    adv_group.add_argument('--sampling-spacing', type=float, default=1.0,
                           help='Candidate sampling lattice spacing inside sampling spheres, in Å')
    adv_group.add_argument('--sphere-radius', type=float, default=5.0,
                           help='Candidate sampling sphere radius around candidate groups, in Å')
    adv_group.add_argument('--temperature', type=float, default=298.0, help='Electrostatic temperature, in K (cationize)')
    adv_group.add_argument('--solvent-dielectric', type=float, default=78.5, help='Solvent relative permittivity (cationize)')
    adv_group.add_argument('--salt', type=float, default=0.15, help='Symmetric monovalent salt concentration, in M (cationize)')
    adv_group.add_argument('--solute-dielectric', type=float, default=2.0, help='PB solute dielectric (apbs/pbsa only)')
    adv_group.add_argument('--pb-ion-radius', type=float, default=2.0, help='PB electrolyte ion exclusion radius, in Å')
    adv_group.add_argument('--pb-spacing', type=float, default=0.75, help='Maximum PB fine-grid spacing, in Å (apbs/pbsa only)')
    adv_group.add_argument('--apbs', help='Explicit APBS executable path or name')
    adv_group.add_argument('--pbsa', help='Explicit Amber PBSA executable path or name')
    adv_group.add_argument('--pbsa-nonlinear', action=argparse.BooleanOptionalAction, default=False,
                           help='PBSA only: solve nonlinear PB instead of linear ICCG')
    adv_group.add_argument('--keep-maps', action=argparse.BooleanOptionalAction, default=False,
                           help='Retain per-step APBS/PBSA DX electrostatic potential maps')
    adv_group.add_argument('--engine-executable', help='Explicit path to serial Amber sander or pmemd executable')
    adv_group.add_argument('--restraint-k', type=float, default=10.0,
                           help='Harmonic position restraint force constant, in kcal/(mol Å²)')
    adv_group.add_argument('--min-tolerance', type=float, default=0.1,
                           help='Minimization RMS force tolerance, in kcal/(mol Å)')
    adv_group.add_argument('--min-steps', type=int, default=20000,
                           help='Maximum minimization iterations')
    adv_group.add_argument('--beam-width', type=int, default=8,
                           help='Steric rotamer beam-search width')


def parser(*, prog: str = 'supercharge-protein', default_mode: str | None = None):
    del default_mode
    command = argparse.ArgumentParser(
        prog=prog,
        formatter_class=_HelpFormatter,
        description=(
            'Unified progressive protein supercharging: cationization (carboxyl amidation, +2 e/site), '
            'anionization (amine succinylation, -2 e/site), and mixed ampholytic charge patterning, '
            'with validated Amber, OpenMM, and GROMACS exports.'
        ),
        epilog=(
            'Examples:\n'
            '  supercharge-protein doctor\n'
            '  supercharge-protein prepare input.pdb -o prepared\n'
            '  supercharge-protein cationize -i prepared/protein.pdb -o out_cat -f amber openmm gromacs\n'
            '  supercharge-protein anionize  -i prepared/protein.pdb -o out_ani -p 25 50 75 100\n'
            '  supercharge-protein mix       -i prepared/protein.pdb -o out_mix --cationize 25 --anionize 25\n'
            '\n'
            'Run `supercharge-protein <command> --help` for detailed options and examples.'
        ),
    )
    subcommands = command.add_subparsers(dest='command', required=True)

    retrieve = subcommands.add_parser(
        'fetch',
        help='Download a deposited PDB and/or UniProt sequence record',
        formatter_class=_HelpFormatter,
        epilog='Example:\n  supercharge-protein fetch --pdb 1N5U --uniprot P02768 -o fetched',
    )
    retrieve.add_argument('--pdb', help='Four-character PDB ID (deposited file is preserved verbatim)')
    retrieve.add_argument('--uniprot', help='UniProt accession or entry name (no structure is chosen automatically)')
    retrieve.add_argument('-o', '--output', type=Path, required=True, help='New directory for downloaded records')

    modeling = subcommands.add_parser(
        'model',
        help='Optional full native model with installed MODELLER or ESMFold2 (then run prepare)',
        formatter_class=_HelpFormatter,
        epilog='Example:\n  supercharge-protein model --method esmfold --fasta seq.fasta -o modeled',
    )
    modeling.add_argument('--method', choices=['modeller', 'esmfold'], required=True, help='Optional modeler')
    modeling.add_argument('--fasta', type=Path, required=True, help='One complete native chain (20 canonical amino acids)')
    modeling.add_argument('-i', '--pdb', type=Path, help='Native incomplete template PDB (required for MODELLER only)')
    modeling.add_argument('-o', '--output', type=Path, required=True, help='New directory for model, provenance and logs')
    modeling.add_argument('--python', help='Python executable of the optional modeler')
    modeling.add_argument('--esmfold-model', choices=['fast', 'full'], default='fast', help='ESMFold2 checkpoint')
    modeling.add_argument('--model-revision', default='main', help='Hugging Face checkpoint revision')
    modeling.add_argument('--device', choices=['auto', 'cpu', 'cuda'], default='auto', help='ESMFold2 device')

    check = subcommands.add_parser(
        'check',
        help='Read-only protein PDB adequacy check',
        formatter_class=_HelpFormatter,
        epilog='Example:\n  supercharge-protein check prepared/protein.pdb --json check.json',
    )
    check.add_argument('pdb', type=Path, help='Path to protein PDB file')
    check.add_argument('--json', type=Path, help='Write a new machine-readable JSON report')

    prepare = subcommands.add_parser(
        'prepare',
        help='Repair missing heavy atoms with PDBFixer and assign histidine states with PROPKA',
        formatter_class=_HelpFormatter,
        epilog='Example:\n  supercharge-protein prepare raw.pdb -o prepared --ph 7.4',
    )
    prepare.add_argument('pdb', type=Path, help='Native protein-only PDB; supplied coordinates and states are preserved')
    prepare.add_argument('-o', '--output', type=Path, required=True, help='New directory for original.pdb, protein.pdb and preparation.log')
    prepare.add_argument('--ph', type=float, default=7.4, help='Initial histidine PROPKA pH')
    prepare.add_argument('--protonation', choices=['propka', 'fixed'], default='propka',
                         help='propka assigns histidine charge; fixed retains supplied states')
    prepare.add_argument('--uniprot-record', type=Path, help='Optional local uniprot.json from fetch for intrachain disulfide verification')

    doctor = subcommands.add_parser(
        'doctor',
        help='Report Python dependencies, bundled residue libraries, and optional external binaries',
        formatter_class=_HelpFormatter,
        epilog='Example:\n  supercharge-protein doctor',
    )
    doctor.add_argument('--json', action='store_true', help='Print dependency report as JSON without writing files')

    pack = subcommands.add_parser(
        'pack-library',
        help='Package custom .lib + .frcmod templates into a verified manifest.json for --parameters',
        formatter_class=_HelpFormatter,
        epilog=(
            'Example:\n'
            '  supercharge-protein pack-library --dir my_acetyl_params --mode anionize '
            '--template LAC:LYS:internal:side:0 --allow-partial'
        ),
    )
    pack.add_argument('--dir', type=Path, required=True, help='Folder containing <NAME>.lib and optional *.frcmod files')
    pack.add_argument('--mode', choices=['cationize', 'anionize', 'mixed'], required=True,
                      help='Target chemistry mode: cationize (carboxyls), anionize (amines), or mixed')
    pack.add_argument('--template', action='append', required=True, metavar='NAME:PARENT:CONTEXT:GROUPS:CHARGE',
                      help='Template spec (repeatable), e.g. LAC:LYS:internal:side:0 or AMD:ASP:internal:side:0')
    pack.add_argument('--allow-partial', action='store_true', default=False,
                      help='Allow modifying only the parameterized residue contexts while skipping unparameterized sites')
    pack.add_argument('--fixed-ion', action='append', default=[], metavar='NAME:ATOM:KIND[:CHARGE]',
                      help='Optional PROPKA fixed ion center (KIND: amine or carboxylate), e.g. HMD:N6:amine:1')
    pack.add_argument('--no-verify', action='store_true', default=False,
                      help='Skip OpenMM ff14SB ForceField XML verification check')

    run_parsers = {}
    cat_sub = subcommands.add_parser(
        'cationize',
        help='Progressive carboxyl amidation (+2 e/site on Asp/Glu side chains and C termini)',
        description=(
            'Progressive protein cationization via ethylenediamine amidation (-COO- -> -C(=O)-NH-CH2-CH2-NH3+, '
            '+2 e/site) on Asp/Glu side chains and C termini, ranked by electrostatic potential (Coulomb, APBS, or PBSA).'
        ),
        epilog=(
            'Examples:\n'
            '  supercharge-protein cationize -i prepared/protein.pdb -o out_cat\n'
            '  supercharge-protein cationize -i prepared/protein.pdb -o out_cat -p 25 50 100 -f amber openmm gromacs --force-field ff19SB\n'
            '  supercharge-protein cationize -i prepared/protein.pdb -o out_cat --solver apbs --restraint-atoms heavy\n'
            '  supercharge-protein cationize --init-config run_cat.toml && supercharge-protein cationize -c run_cat.toml'
        ),
        formatter_class=_HelpFormatter,
    )
    _add_single_mode_arguments(cat_sub, fixed_mode='cationize')
    run_parsers['cationize'] = cat_sub

    ani_sub = subcommands.add_parser(
        'anionize',
        help='Progressive amine succinylation (-2 e/site on Lys side chains and N termini)',
        description=(
            'Progressive protein anionization via succinic anhydride acylation (-NH3+ -> -NH-C(=O)-CH2-CH2-COO-, '
            '-2 e/site) on Lys side chains and N termini, ranked by solvent-accessible volume.'
        ),
        epilog=(
            'Examples:\n'
            '  supercharge-protein anionize -i prepared/protein.pdb -o out_ani\n'
            '  supercharge-protein anionize -i prepared/protein.pdb -o out_ani -p 25 50 100 -f amber openmm gromacs --force-field ff19SB\n'
            '  supercharge-protein anionize --init-config run_ani.toml && supercharge-protein anionize -c run_ani.toml'
        ),
        formatter_class=_HelpFormatter,
    )
    _add_single_mode_arguments(ani_sub, fixed_mode='anionize')
    run_parsers['anionize'] = ani_sub

    mix = subcommands.add_parser(
        'mix',
        help='Combine cationization and anionization (alternate, cationize-first, or anionize-first)',
        description=(
            'Apply both cationization (+2 e/site on native carboxyls) and anionization (-2 e/site on native amines) '
            'to one protein.\n\n'
            'Scientific caveats:\n'
            '  1. Wet-lab non-orthogonality: sequential one-pot EDC/ethylenediamine and succinic anhydride are not\n'
            '     mutually orthogonal without protecting-group or solid-phase masking (introduced amines and carboxylates\n'
            '     would cross-react). In silico, introduced arms remain locked against cross-reaction.\n'
            '  2. Order dependence: cationization uses electrostatic potential while anionization uses accessible volume;\n'
            '     alternate (--start-with cationize vs anionize), cationize-first, and anionize-first can choose different\n'
            '     local site orders.'
        ),
        epilog=(
            'Examples:\n'
            '  supercharge-protein mix -i prepared/protein.pdb -o out_mix --cationize 25 --anionize 25\n'
            '  supercharge-protein mix -i prepared/protein.pdb -o out_mix --cationize 25 --anionize 25 --order alternate --start-with anionize\n'
            '  supercharge-protein mix -i prepared/protein.pdb -o out_mix --cationize 50 --anionize 25 --order cationize-first -f amber openmm gromacs\n'
            '  supercharge-protein mix --init-config run_mix.toml && supercharge-protein mix -c run_mix.toml'
        ),
        formatter_class=_HelpFormatter,
    )
    _add_mix_arguments(mix)
    run_parsers['mix'] = mix

    command.run_parsers = run_parsers
    command.run_parser = cat_sub
    return command


def installed_settings():
    for filename in ('supercharge-protein-settings.json', 'cationize-protein-settings.json', 'anionize-protein-settings.json'):
        path = Path(sys.prefix) / filename
        if not path.exists():
            continue
        if path.is_symlink():
            raise ValueError('Installation settings must not be symlinks')
        value = json.loads(path.read_text())
        if not isinstance(value, dict) or value.get('schema_version') != 1:
            raise ValueError('Unsupported installation settings format')
        return value
    return {}


def run_choices(args, settings, project, *, mode: str):
    del project
    defaults = {'engine': 'openmm', 'force_field': 'ff14SB'}
    if mode == 'cationize':
        defaults['solver'] = 'coulomb'
    output = Path(args.output)
    previous = {}
    if output.is_symlink():
        raise ValueError('Output directories must not be symlinks')
    if output.exists():
        marker = output / 'RUN.json'
        if not output.is_dir() or marker.is_symlink() or not marker.is_file():
            raise ValueError('Existing output is not a recognized committed run; use a new directory')
        previous = json.loads(marker.read_text())
        if not isinstance(previous, dict) or previous.get('schema_version') != 2:
            raise ValueError('Existing run has an unsupported configuration format')
        if previous.get('mode') and previous['mode'] != mode:
            raise ValueError(f'Existing run uses mode {previous["mode"]!r}, not {mode!r}')
        if any(key not in previous for key in defaults):
            raise ValueError('Existing run is missing its scientific choices')
    selected = {
        key: getattr(args, key, None) or previous.get(key) or settings.get(key, default)
        for key, default in defaults.items()
    }
    for key, value in selected.items():
        if value not in _CHOICES[key]:
            raise ValueError(f'Unknown saved {key}: {value!r}')
    if mode == 'anionize':
        selected['solver'] = 'not-used'
    return selected


def _apply_toml_config(command, argv, args, *, subname: str):
    subparser = command.run_parsers[subname]
    if args.config is not None:
        from .config import load_config
        choices = {action.dest: tuple(action.choices) for action in subparser._actions if action.choices}
        choices.update(
            mode=('cationize', 'anionize', 'mix'),
            force_field=_CHOICES['force_field'],
            protonation=('propka', 'fixed'),
            order=_CHOICES['order'],
            start_with=_CHOICES['start_with'],
        )
        try:
            values = load_config(args.config, choices, mode=subname)
        except (OSError, ValueError) as exc:
            command.error(str(exc))
        cfg_mode = values.pop('mode', None)
        if cfg_mode is not None and cfg_mode != subname:
            command.error(f'Configuration specifies mode={cfg_mode!r}, conflicting with subcommand {subname!r}')
        if args.pdb is not None:
            for key in ('pdb', 'topology', 'coordinates'):
                values.pop(key, None)
        elif args.topology is not None:
            values.pop('pdb', None)
            if args.coordinates is None:
                values.pop('coordinates', None)
        subparser.set_defaults(**values)
        args = command.parse_args(argv)
    if (args.pdb is None) == (args.topology is None):
        command.error('supply exactly one of -i/--pdb or --topology (or set it in -c/--config)')
    if args.topology is not None and args.coordinates is None:
        command.error('--coordinates is required with --topology')
    if args.pdb is not None and args.coordinates is not None:
        command.error('--coordinates is only valid with --topology')
    if args.output is None:
        command.error('-o/--output is required (or set output.directory in -c/--config)')
    return args


def _saved_run_metadata(output):
    out = Path(output)
    if out.is_symlink():
        return None
    candidates = (
        out / 'RUN.json',
        out / 'MIX_RUN.json',
        out / 'internal' / 'stage1_cationize' / 'RUN.json',
        out / 'internal' / 'stage1_anionize' / 'RUN.json',
    )
    for candidate in candidates:
        if not candidate.is_symlink() and candidate.is_file():
            try:
                data = json.loads(candidate.read_text(encoding='utf-8'))
            except (OSError, ValueError):
                continue
            if isinstance(data, dict):
                return data
    return None


def _saved_mix_choices(output):
    out = Path(output)
    if out.is_symlink():
        return {}
    marker = out / 'MIX_RUN.json'
    if marker.is_symlink() or not marker.is_file():
        return {}
    try:
        saved = json.loads(marker.read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return {}
    if not isinstance(saved, dict):
        return {}
    result = {}
    for key in ('force_field', 'engine', 'solver'):
        val = saved.get(key)
        if val in _CHOICES.get(key, ()):
            result[key] = val
    return result


def _resolve_platform(requested, output):
    if requested != 'auto':
        return requested
    saved = _saved_run_metadata(output)
    if saved is not None and saved.get('platform'):
        return saved['platform']
    from .minimization import fastest_platform
    chosen = fastest_platform()
    LOG.info('Platform auto selected %s', chosen)
    return chosen


def _resolve_threads(requested, platform, output):
    if requested != 'auto':
        return int(requested)
    saved = _saved_run_metadata(output)
    if saved is not None and saved.get('threads') is not None:
        return int(saved['threads'])
    return min(8, os.cpu_count() or 1) if platform == 'CPU' else 1


def _configure_logging(verbose: bool):
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.WARNING,
        format='%(levelname)s: %(message)s',
    )
    logging.getLogger().setLevel(logging.DEBUG if verbose else logging.WARNING)
    logging.getLogger('supercharge_protein').setLevel(logging.DEBUG if verbose else logging.INFO)


def main(argv=None, *, prog: str = 'supercharge-protein', default_mode: str | None = None):
    raw_argv = list(sys.argv[1:] if argv is None else argv)
    # Backward compatibility for drop-in cationize-protein / anionize-protein aliases
    if default_mode is not None and raw_argv and raw_argv[0] == 'run':
        raw_argv[0] = normalize_mode(default_mode)
    command = parser(prog=prog, default_mode=default_mode)
    args = command.parse_args(raw_argv)

    if args.command == 'model':
        from .modeling import build_model
        print(f'Optional native modeling: {args.method}; PDBFixer preparation remains the default.', flush=True)
        try:
            report = build_model(
                args.fasta, args.output, method=args.method, template=args.pdb,
                esmfold_model=args.esmfold_model, device=args.device,
                python=args.python, revision=args.model_revision,
            )
        except (ValueError, RuntimeError, OSError, ImportError) as exc:
            print(f'Native modeling: FAIL\nERROR: {exc}', file=sys.stderr)
            return 1
        print('\n'.join(report['messages']))
        print(f'Structural candidate: {args.output}/protein.pdb')
        return 0

    if args.command == 'fetch':
        from .fetch import fetch
        try:
            report = fetch(args.output, pdb_id=args.pdb, uniprot_id=args.uniprot)
        except (ValueError, OSError) as exc:
            print(f'Database retrieval: FAIL\nERROR: {exc}', file=sys.stderr)
            return 1
        print('\n'.join(report['messages']))
        print(f'Downloaded records: {args.output}')
        return 0

    if args.command == 'doctor':
        from .dependencies import format_report, inspect_dependencies
        try:
            settings = installed_settings()
            project = _project_root(settings)
            report = inspect_dependencies(
                project, sys.executable,
                **{key: settings.get(key, default)
                   for key, default in {'engine': 'openmm', 'solver': 'coulomb', 'force_field': 'ff14SB'}.items()},
            )
        except (ValueError, OSError) as exc:
            command.error(str(exc))
        print(json.dumps(report, indent=2) if args.json else format_report(report))
        return 0 if report['capabilities']['runtime']['available'] else 1

    if args.command == 'pack-library':
        from .pack_library import pack_library
        try:
            report = pack_library(
                args.dir,
                mode=args.mode,
                template_specs=args.template,
                allow_partial=args.allow_partial,
                fixed_ion_specs=args.fixed_ion,
                verify_openmm=not args.no_verify,
            )
        except (ValueError, RuntimeError, OSError, ImportError) as exc:
            print(f'Library packaging: FAIL\nERROR: {exc}', file=sys.stderr)
            return 1
        print(
            f"Library packed: PASS ({len(report['templates'])} template(s): {', '.join(report['templates'])}; "
            f"mode={report['mode']}; allow_partial={report['allow_partial']}; "
            f"fixed_elements={report['fixed_elements']}; openmm_ff14SB={'OK' if report['verified_openmm_ff14sb'] else 'skipped'})"
        )
        print(f"Manifest written: {report['manifest']}")
        return 0

    if args.command == 'check':
        from .preflight import check_pdb
        try:
            report = check_pdb(args.pdb, args.json)
        except (ValueError, OSError) as exc:
            command.error(str(exc))
        print(f"PDB check: {'PASS' if report['ok'] else 'FAIL'}; {report['residue_count']} residues, {report['atom_count']} atoms")
        for issue in report['issues']:
            print(f"{issue['severity'].upper()}: {issue['message']} {issue['action']}")
        return 0 if report['ok'] else 1

    if args.command == 'prepare':
        from .preparation import prepare_pdb
        try:
            report = prepare_pdb(
                args.pdb, args.output, pH=args.ph, protonation=args.protonation,
                uniprot_record=args.uniprot_record,
            )
        except (ValueError, RuntimeError, OSError, ImportError) as exc:
            print(f'PDB preparation: FAIL\nERROR: {exc}', file=sys.stderr)
            return 1
        print('\n'.join(report['messages']))
        print(f'Prepared PDB: {report["pdb"]}')
        return 0

    if args.command == 'mix':
        if args.init_config is not None:
            from .config import render_config, write_new
            defaults = vars(command.parse_args(['mix']))
            defaults.update(
                mode='mix', pdb=None, output=None,
                cationize='25', anionize='25', order='alternate', start_with='cationize',
                engine='openmm', solver='coulomb', force_field='ff14SB',
                platform='auto', threads='auto', restraint_atoms='backbone',
                cationize_probe_radius=1.369, anionize_probe_radius=1.4,
            )
            text = render_config(defaults, mode='mix').replace('# pdb =', 'pdb = "prepared/protein.pdb"', 1)
            text = text.replace('# directory =', 'directory = "mixed_cat25_ani25"', 1)
            try:
                write_new(args.init_config, text)
            except OSError as exc:
                command.error(str(exc))
            print(f'Configuration template (mix): {args.init_config}')
            return 0

        args = _apply_toml_config(command, raw_argv, args, subname='mix')
        if args.cationize is None or args.anionize is None:
            command.error('--cationize and --anionize are required (or set under [mix] in -c/--config)')
        _configure_logging(args.verbose)
        try:
            from .dependencies import find_executable

            settings = installed_settings()
            project = _project_root(settings)
            saved_mix = _saved_mix_choices(args.output)
            field = args.force_field or saved_mix.get('force_field') or settings.get('force_field', 'ff14SB')
            engine = args.engine or saved_mix.get('engine') or settings.get('engine', 'openmm')
            solver = args.solver or saved_mix.get('solver') or settings.get('solver', 'coulomb')
            binary = (args.apbs if solver == 'apbs' else args.pbsa) if solver != 'coulomb' else 'not-used'
            if solver != 'coulomb':
                binary = binary or find_executable(solver, project)
                saved = (settings.get('executables') or {}).get(solver)
                if not binary and saved and Path(saved).is_file() and os.access(saved, os.X_OK):
                    binary = saved
                if not binary:
                    raise ValueError(
                        f'{solver.upper()} was not found; install it separately or provide --{solver} /path/to/{solver}'
                    )
            apbs = APBSConfig(
                executable=binary, temperature_K=args.temperature,
                solute_dielectric=args.solute_dielectric, solvent_dielectric=args.solvent_dielectric,
                salt_M=args.salt, ion_radius_A=args.pb_ion_radius, spacing_A=args.pb_spacing,
            )
            formats = tuple(dict.fromkeys(args.formats))
            platform = _resolve_platform(args.platform, args.output) if engine == 'openmm' else 'CPU'
            threads = _resolve_threads(args.threads, platform, args.output) if engine == 'openmm' else 1
            cat_params = args.cationize_parameters or default_parameters('cationize')
            ani_params = args.anionize_parameters or default_parameters('anionize')
            LOG.info(
                'Mixed run settings (%s%s): cationize=%s%%, anionize=%s%%; engine=%s (%s, %d threads); solver=%s; force field=%s; restraints=%s',
                args.order,
                f', start={args.start_with}' if args.order == 'alternate' else '',
                args.cationize, args.anionize, engine, platform, threads, solver, field, args.restraint_atoms,
            )
            mix_cfg = MixConfig(
                output_dir=args.output,
                cationize_percent=args.cationize,
                anionize_percent=args.anionize,
                cationize_parameters_dir=cat_params,
                anionize_parameters_dir=ani_params,
                mixed_parameters_dir=args.mixed_parameters,
                order=args.order,
                start_with=args.start_with,
                apbs=apbs,
                topology_path=args.topology,
                coordinates_path=args.coordinates,
                pdb_path=args.pdb,
                cationize_probe_radius_A=args.cationize_probe_radius,
                anionize_probe_radius_A=args.anionize_probe_radius,
                sampling_spacing_A=args.sampling_spacing,
                keep_maps=args.keep_maps,
                platform=platform,
                restraint_kcal_A2=args.restraint_k,
                restraint_atoms=args.restraint_atoms,
                tolerance_kcal_A=args.min_tolerance,
                max_iterations=args.min_steps,
                beam_width=args.beam_width,
                force_field=field,
                engine=engine,
                engine_executable=args.engine_executable,
                solver=solver,
                pbsa_nonlinear=args.pbsa_nonlinear,
                protonation=args.protonation,
                pH=args.ph,
                formats=formats,
                sphere_radius_A=args.sphere_radius,
                threads=threads,
                export_every_step=args.export_every_step,
                cationize_site_order_path=args.cationize_site_order,
                anionize_site_order_path=args.anionize_site_order,
                relaxed_ranking=args.rerank_each_step,
            )
            from .config import render_config, write_new
            resolved = dict(
                vars(args), mode='mix', engine=engine, solver=solver, force_field=field,
                platform=platform, threads=threads, formats=list(formats),
            )
            if solver != 'coulomb':
                resolved[solver] = binary
            if args.write_config is not None:
                write_new(args.write_config, render_config(resolved, base_dir=args.write_config.resolve().parent, mode='mix'))
            run_toml_text = render_config(resolved, base_dir=Path(args.output).resolve(), mode='mix')
            result = run_mix(mix_cfg)
            output = Path(args.output)
            run_toml = output / 'run.toml'
            if (output / 'MIX_RUN.json').is_file() and not run_toml.exists() and not run_toml.is_symlink():
                write_new(run_toml, run_toml_text)
        except Exception as exc:
            if not isinstance(exc, (ValueError, RuntimeError, OSError, ImportError)) and type(exc).__name__ != 'OpenMMException':
                raise
            logging.error('%s', exc)
            return 1
        LOG.info(
            'Complete [mixed/%s]: %d/%d carboxyls cationized, %d/%d amines anionized (charge %.1f -> %.1f e); stages %s',
            result['order'], result['cationized_groups'], result['total_carboxyl_groups'],
            result['anionized_groups'], result['total_amine_groups'],
            result['native_charge_e'], result['final_charge_e'], ', '.join(result['stages']),
        )
        return 0

    # Single-mode: cationize or anionize
    if args.init_config is not None:
        from .config import render_config, write_new
        target_mode = normalize_mode(args.command)
        spec = mode_spec(target_mode)
        defaults = vars(command.parse_args([target_mode]))
        defaults.update(
            mode=target_mode, pdb=None, parameters=None, output=None,
            engine='openmm', solver='coulomb', force_field='ff14SB',
            platform='auto', threads='auto', restraint_atoms='backbone',
            probe_radius=spec.default_probe_radius,
            percentages=['25', '50', '75', '100'],
        )
        text = render_config(defaults, mode=target_mode).replace('# pdb =', 'pdb = "prepared/protein.pdb"', 1)
        text = text.replace('# directory =', f'directory = "{target_mode}_series"', 1)
        try:
            write_new(args.init_config, text)
        except OSError as exc:
            command.error(str(exc))
        print(f'Configuration template ({target_mode}): {args.init_config}')
        return 0

    args = _apply_toml_config(command, raw_argv, args, subname=args.command)
    mode = normalize_mode(args.command)
    spec = mode_spec(mode)
    _configure_logging(args.verbose)
    try:
        from .dependencies import find_executable

        settings = installed_settings()
        project = _project_root(settings)
        choices = run_choices(args, settings, project, mode=mode)
        field, engine, solver = choices['force_field'], choices['engine'], choices['solver']
        parameters_dir = args.parameters if args.parameters is not None else default_parameters(mode)
        probe_radius = spec.default_probe_radius if args.probe_radius is None else float(args.probe_radius)
        binary = 'not-used'
        apbs = None
        if mode == 'cationize':
            binary = (args.apbs if solver == 'apbs' else args.pbsa) if solver != 'coulomb' else 'not-used'
            if solver != 'coulomb':
                binary = binary or find_executable(solver, project)
                saved = (settings.get('executables') or {}).get(solver)
                if not binary and saved and Path(saved).is_file() and os.access(saved, os.X_OK):
                    binary = saved
                if not binary:
                    raise ValueError(
                        f'{solver.upper()} was not found; install it separately (docs/INSTALL.md) '
                        f'or provide --{solver} /path/to/{solver}'
                    )
            apbs = APBSConfig(
                executable=binary, temperature_K=args.temperature,
                solute_dielectric=args.solute_dielectric, solvent_dielectric=args.solvent_dielectric,
                salt_M=args.salt, ion_radius_A=args.pb_ion_radius, spacing_A=args.pb_spacing,
            )
        formats = tuple(dict.fromkeys(args.formats))
        platform = _resolve_platform(args.platform, args.output) if engine == 'openmm' else 'CPU'
        threads = _resolve_threads(args.threads, platform, args.output) if engine == 'openmm' else 1
        if mode == 'cationize':
            LOG.info(
                'Run settings [cationize]: engine=%s (%s, %d threads); solver=%s; force field=%s; restraints=%s; probe=%.4g A',
                engine, platform, threads, solver, field, args.restraint_atoms, probe_radius,
            )
        else:
            LOG.info(
                'Run settings [anionize]: engine=%s (%s, %d threads); ranking=accessible-volume-v1; force field=%s; restraints=%s; probe=%.4g A',
                engine, platform, threads, field, args.restraint_atoms, probe_radius,
            )
        config = WorkflowConfig(
            output_dir=args.output, parameters_dir=parameters_dir, mode=mode,
            apbs=apbs, probe_radius_A=probe_radius,
            topology_path=args.topology, coordinates_path=args.coordinates,
            pdb_path=args.pdb, percentages=tuple(args.percentages),
            sampling_spacing_A=args.sampling_spacing, keep_maps=args.keep_maps,
            platform=platform, beam_width=args.beam_width,
            sphere_radius_A=args.sphere_radius, threads=threads,
            export_every_step=args.export_every_step, site_order_path=args.site_order,
            relaxed_ranking=args.rerank_each_step, max_iterations=args.min_steps,
            restraint_kcal_A2=args.restraint_k, restraint_atoms=args.restraint_atoms,
            tolerance_kcal_A=args.min_tolerance, force_field=field, engine=engine,
            engine_executable=args.engine_executable, solver=solver if mode == 'cationize' else 'coulomb',
            pbsa_nonlinear=args.pbsa_nonlinear, protonation=args.protonation,
            pH=args.ph, formats=formats,
        )
        from .config import render_config, write_new
        resolved = dict(
            vars(args), mode=mode, engine=engine, solver=solver, force_field=field,
            platform=platform, threads=threads, formats=list(formats), probe_radius=probe_radius,
        )
        if args.parameters is None:
            resolved['parameters'] = None
        if mode == 'cationize' and solver != 'coulomb':
            resolved[solver] = binary
        if args.write_config is not None:
            write_new(
                args.write_config,
                render_config(resolved, base_dir=args.write_config.resolve().parent, mode=mode),
            )
        run_toml_text = render_config(resolved, base_dir=Path(args.output).resolve(), mode=mode)
        result = run(config)
        output = Path(args.output)
        run_toml = output / 'run.toml'
        if (output / 'RUN.json').is_file() and not run_toml.exists() and not run_toml.is_symlink():
            write_new(run_toml, run_toml_text)
    except Exception as exc:
        if not isinstance(exc, (ValueError, RuntimeError, OSError, ImportError)) and type(exc).__name__ != 'OpenMMException':
            raise
        logging.error('%s', exc)
        return 1
    LOG.info(
        'Complete [%s]: %d/%d %s groups modified; stages %s',
        mode, result['final_modified_groups'], result['total_groups'], spec.group_noun, ', '.join(result['stages']),
    )
    return 0


def main_cationize(argv=None):
    """Drop-in ``cationize-protein`` CLI alias."""
    return main(argv, prog='cationize-protein', default_mode='cationize')


def main_anionize(argv=None):
    """Drop-in ``anionize-protein`` CLI alias."""
    return main(argv, prog='anionize-protein', default_mode='anionize')
