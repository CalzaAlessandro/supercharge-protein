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
    'solver': ('apbs', 'pbsa', 'coulomb'),
    'force_field': ('ff14SB', 'ff19SB', 'ff99SBildn'),
}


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


def _add_run_arguments(execute, *, fixed_mode: str | None = None):
    io_group = execute.add_argument_group('Inputs and outputs')
    source = io_group.add_mutually_exclusive_group()
    source.add_argument('--pdb', type=Path, help='Native PDB with complete heavy atoms and explicit histidine states')
    source.add_argument('--topology', type=Path, help='Prepared protein-only topology: Amber (.parm7/.prmtop), GROMACS (.top), CHARMM (.psf) or OpenMM (.xml)')
    io_group.add_argument('--coordinates', type=Path, help='Coordinates matching --topology (.rst7/.inpcrd, .gro, .crd/.pdb or state.json), required with --topology')
    io_group.add_argument('--output', type=Path, help='New output directory or the same verified run to resume')
    io_group.add_argument('--percentages', nargs='+', default=['25', '50', '75', '100'],
                          help='Percentages of all targetable groups, rounded half up; 0%% is always exported')
    io_group.add_argument('--formats', nargs='+', choices=['amber', 'openmm', 'gromacs'], default=['amber'],
                          help='Physical parameter exports; PDB and OpenMM XML/JSON checkpoints are always retained')
    io_group.add_argument('--parameters', type=Path, default=None,
                          help='Residue libraries; default uses the bundled validated library for the selected mode')

    core_group = execute.add_argument_group('Core scientific settings')
    if fixed_mode is None:
        core_group.add_argument('--mode', choices=VALID_MODES, default=None,
                                help='Supercharging chemistry: cationize (carboxyl amidation) or anionize (amine succinylation)')
    else:
        execute.set_defaults(mode=fixed_mode)
    core_group.add_argument('--force-field', choices=_CHOICES['force_field'],
                            help='Protein force field (default: ff14SB or saved preference)')
    core_group.add_argument('--protonation', choices=['propka', 'fixed'], default='propka',
                            help='Native protonation checks at baseline and each step')
    core_group.add_argument('--ph', type=float, default=7.4,
                            help='PROPKA pH; introduced charged groups remain fixed (+1 ammonium / -1 succinyl carboxylate)')
    core_group.add_argument('--engine', choices=_CHOICES['engine'],
                            help='Minimization engine (default: openmm; amber/sander/pmemd require AmberTools/Amber)')
    core_group.add_argument('--restraint-atoms', choices=['backbone', 'heavy'], default='backbone',
                            help='Restrained native atoms: backbone (MD default) or heavy (anchors crystal native heavy atoms for docking)')
    if fixed_mode != 'anionize':
        core_group.add_argument('--solver', choices=_CHOICES['solver'],
                                help='Electrostatic potential model for cationize (default: coulomb; apbs/pbsa use external binaries)')
    else:
        execute.set_defaults(solver='coulomb')

    perf_group = execute.add_argument_group('Performance and execution control')
    perf_group.add_argument('--platform', choices=['auto', 'CPU', 'CUDA', 'OpenCL', 'Reference'], default='auto',
                            help='OpenMM platform; auto picks CUDA, then OpenCL, then CPU')
    perf_group.add_argument('--threads', type=_parse_threads, default='auto',
                            help='OpenMM CPU threads (auto uses up to 8 cores on CPU or 1 alongside GPU)')
    perf_group.add_argument('--relaxed-ranking', action=argparse.BooleanOptionalAction, default=False,
                            help='Rank every step on the minimized structure instead of planning on the input structure')
    perf_group.add_argument('--site-order', type=Path,
                            help='Follow a custom site order file (plain text e.g. A:42 / A:199, chain,residue[,group] CSV, or saved SITE_ORDER.csv)')
    perf_group.add_argument('--export-every-step', action=argparse.BooleanOptionalAction, default=False,
                            help='Export and round-trip validate every substitution step, not only saved stages')
    perf_group.add_argument('--verbose', action='store_true', help='Enable debug logging')

    cfg_group = execute.add_argument_group('Configuration file')
    cfg_group.add_argument('--config', type=Path, help='TOML settings file; explicit flags override it')
    cfg_group.add_argument('--init-config', type=Path, metavar='PATH', help='Write an annotated TOML template to a new file and exit')
    cfg_group.add_argument('--write-config', type=Path, metavar='PATH', help='Save resolved settings of this run to a new TOML file')

    adv_group = execute.add_argument_group('Advanced physics, ranking, and restraint options')
    adv_group.add_argument('--probe-radius', type=float, default=None,
                           help='Probe radius in Å (default: 1.369 Å for cationize, 1.4 Å for anionize)')
    adv_group.add_argument('--sampling-spacing', '--grid-spacing', type=float, default=1.0,
                           help='Lattice spacing inside candidate sampling spheres in Å')
    adv_group.add_argument('--sphere-radius', type=float, default=5.0,
                           help='Sampling sphere radius around candidate groups in Å')
    if fixed_mode != 'anionize':
        adv_group.add_argument('--temperature', type=float, default=298.0, help='Electrostatic temperature in K (cationize)')
        adv_group.add_argument('--solvent-dielectric', type=float, default=78.5, help='Solvent relative permittivity (cationize)')
        adv_group.add_argument('--salt', type=float, default=0.15, help='Symmetric monovalent salt concentration in M (cationize)')
        adv_group.add_argument('--solute-dielectric', type=float, default=2.0, help='PB solute dielectric (apbs/pbsa)')
        adv_group.add_argument('--pb-ion-radius', type=float, default=2.0, help='PB electrolyte ion exclusion radius in Å')
        adv_group.add_argument('--pb-spacing', type=float, default=0.75, help='Maximum PB fine-grid spacing in Å')
        adv_group.add_argument('--apbs', help='Explicit APBS executable path or name')
        adv_group.add_argument('--pbsa', help='Explicit Amber PBSA executable path or name')
        adv_group.add_argument('--pbsa-nonlinear', action=argparse.BooleanOptionalAction, default=False,
                               help='PBSA only: nonlinear PB solver instead of linear ICCG')
        adv_group.add_argument('--keep-maps', action=argparse.BooleanOptionalAction, default=False,
                               help='Retain per-step APBS/PBSA DX potential maps')
    else:
        execute.set_defaults(
            temperature=298.0, solvent_dielectric=78.5, salt=0.15, solute_dielectric=2.0,
            pb_ion_radius=2.0, pb_spacing=0.75, apbs=None, pbsa=None, pbsa_nonlinear=False, keep_maps=False,
        )
    adv_group.add_argument('--engine-executable', help='Explicit serial sander or pmemd executable')
    adv_group.add_argument('--restraint', type=float, default=10.0, help='Harmonic position restraint in kcal/(mol Å²)')
    adv_group.add_argument('--tolerance', type=float, default=0.1, help='Minimization RMS force tolerance in kcal/(mol Å)')
    adv_group.add_argument('--max-iterations', type=int, default=20000, help='Maximum minimizer iterations')
    adv_group.add_argument('--beam-width', type=int, default=8, help='Steric rotamer beam-search width')


def _add_mix_arguments(mix):
    io_group = mix.add_argument_group('Inputs and outputs')
    source = io_group.add_mutually_exclusive_group()
    source.add_argument('--pdb', type=Path, help='Native PDB with complete heavy atoms and explicit histidine states')
    source.add_argument('--topology', type=Path, help='Prepared protein-only topology (.parm7/.prmtop, .top, .psf or .xml)')
    io_group.add_argument('--coordinates', type=Path, help='Coordinates matching --topology, required with --topology')
    io_group.add_argument('--output', type=Path, required=True, help='New output directory or the same verified mixed run to resume')
    io_group.add_argument('--cationize', type=str, required=True, metavar='PCT',
                          help='Target percentage of eligible carboxyl groups to cationize (0..100)')
    io_group.add_argument('--anionize', type=str, required=True, metavar='PCT',
                          help='Target percentage of eligible amine groups to anionize (0..100)')
    io_group.add_argument('--order', choices=['alternate', 'cationize-first', 'anionize-first'], default='alternate',
                          help='Modification schedule: alternate (balanced step-by-step, default), cationize-first, or anionize-first')
    io_group.add_argument('--start-with', choices=['cationize', 'anionize'], default='cationize',
                          help='First chemistry when --order alternate is used (default: cationize, ranking step 1 on native electrostatics)')
    io_group.add_argument('--formats', nargs='+', choices=['amber', 'openmm', 'gromacs'], default=['amber'],
                          help='Physical parameter exports; PDB and OpenMM XML/JSON checkpoints are always retained')
    io_group.add_argument('--cationize-parameters', type=Path, default=None,
                          help='Custom cationization residue library directory (default: bundled)')
    io_group.add_argument('--anionize-parameters', type=Path, default=None,
                          help='Custom anionization residue library directory (default: bundled)')

    core_group = mix.add_argument_group('Core scientific settings')
    core_group.add_argument('--force-field', choices=_CHOICES['force_field'],
                            help='Protein force field (default: ff14SB or saved preference)')
    core_group.add_argument('--protonation', choices=['propka', 'fixed'], default='propka',
                            help='Native protonation checks at baseline and each step (both +1 ammonium and -1 carboxylate held fixed)')
    core_group.add_argument('--ph', type=float, default=7.4, help='PROPKA pH')
    core_group.add_argument('--engine', choices=_CHOICES['engine'],
                            help='Minimization engine (default: openmm; amber/sander/pmemd require AmberTools/Amber)')
    core_group.add_argument('--restraint-atoms', choices=['backbone', 'heavy'], default='backbone',
                            help='Restrained native atoms: backbone (MD default) or heavy (anchors crystal native heavy atoms)')
    core_group.add_argument('--solver', choices=_CHOICES['solver'],
                            help='Electrostatic potential model for the cationize stage (default: coulomb)')

    perf_group = mix.add_argument_group('Performance and execution control')
    perf_group.add_argument('--platform', choices=['auto', 'CPU', 'CUDA', 'OpenCL', 'Reference'], default='auto',
                            help='OpenMM platform; auto picks CUDA, then OpenCL, then CPU')
    perf_group.add_argument('--threads', type=_parse_threads, default='auto',
                            help='OpenMM CPU threads (auto uses up to 8 cores on CPU or 1 alongside GPU)')
    perf_group.add_argument('--relaxed-ranking', action=argparse.BooleanOptionalAction, default=False,
                            help='Rank every step on the minimized structure instead of planning on the stage input')
    perf_group.add_argument('--cationize-site-order', type=Path, default=None,
                            help='Optional custom site order file for the cationization stage')
    perf_group.add_argument('--anionize-site-order', type=Path, default=None,
                            help='Optional custom site order file for the anionization stage')
    perf_group.add_argument('--export-every-step', action=argparse.BooleanOptionalAction, default=False,
                            help='Export and round-trip validate every substitution step')
    perf_group.add_argument('--verbose', action='store_true', help='Enable debug logging')

    adv_group = mix.add_argument_group('Advanced physics, ranking, and restraint options')
    adv_group.add_argument('--cationize-probe-radius', type=float, default=None,
                           help='Probe radius for cationize stage in Å (default: 1.369 Å)')
    adv_group.add_argument('--anionize-probe-radius', type=float, default=None,
                           help='Probe radius for anionize stage in Å (default: 1.4 Å)')
    adv_group.add_argument('--sampling-spacing', '--grid-spacing', type=float, default=1.0,
                           help='Lattice spacing inside candidate sampling spheres in Å')
    adv_group.add_argument('--sphere-radius', type=float, default=5.0,
                           help='Sampling sphere radius around candidate groups in Å')
    adv_group.add_argument('--temperature', type=float, default=298.0, help='Electrostatic temperature in K (cationize stage)')
    adv_group.add_argument('--solvent-dielectric', type=float, default=78.5, help='Solvent relative permittivity (cationize stage)')
    adv_group.add_argument('--salt', type=float, default=0.15, help='Symmetric monovalent salt concentration in M (cationize stage)')
    adv_group.add_argument('--solute-dielectric', type=float, default=2.0, help='PB solute dielectric (apbs/pbsa)')
    adv_group.add_argument('--pb-ion-radius', type=float, default=2.0, help='PB electrolyte ion exclusion radius in Å')
    adv_group.add_argument('--pb-spacing', type=float, default=0.75, help='Maximum PB fine-grid spacing in Å')
    adv_group.add_argument('--apbs', help='Explicit APBS executable path or name')
    adv_group.add_argument('--pbsa', help='Explicit Amber PBSA executable path or name')
    adv_group.add_argument('--pbsa-nonlinear', action=argparse.BooleanOptionalAction, default=False,
                           help='PBSA only: nonlinear PB solver instead of linear ICCG')
    adv_group.add_argument('--keep-maps', action=argparse.BooleanOptionalAction, default=False,
                           help='Retain per-step APBS/PBSA DX potential maps')
    adv_group.add_argument('--engine-executable', help='Explicit serial sander or pmemd executable')
    adv_group.add_argument('--restraint', type=float, default=10.0, help='Harmonic position restraint in kcal/(mol Å²)')
    adv_group.add_argument('--tolerance', type=float, default=0.1, help='Minimization RMS force tolerance in kcal/(mol Å)')
    adv_group.add_argument('--max-iterations', type=int, default=20000, help='Maximum minimizer iterations')
    adv_group.add_argument('--beam-width', type=int, default=8, help='Steric rotamer beam-search width')


def parser(*, prog: str = 'supercharge-protein', default_mode: str | None = None):
    command = argparse.ArgumentParser(
        prog=prog,
        description='Unified progressive protein supercharging: cationization (carboxyl amidation, +2 e/site) '
                    'and anionization (amine succinylation, -2 e/site), with Amber, OpenMM, and GROMACS exports.',
    )
    subcommands = command.add_subparsers(dest='command', required=True)

    retrieve = subcommands.add_parser('fetch', help='Download a deposited PDB and/or UniProt sequence record')
    retrieve.add_argument('--pdb', help='Four-character PDB ID; deposited file is kept unchanged')
    retrieve.add_argument('--uniprot', help='UniProt accession or entry name; no structure is chosen automatically')
    retrieve.add_argument('--output', type=Path, required=True, help='New directory for downloaded records')

    modeling = subcommands.add_parser('model', help='Optional full native model with installed MODELLER or ESMFold2; then use prepare')
    modeling.add_argument('--method', choices=['modeller', 'esmfold'], required=True, help='Optional modeler; esmfold uses ESMFold2')
    modeling.add_argument('--fasta', type=Path, required=True, help='One complete native chain, 20 canonical amino acids')
    modeling.add_argument('--pdb', type=Path, help='Native incomplete template PDB; required for MODELLER only')
    modeling.add_argument('--output', type=Path, required=True, help='New directory for model, provenance and logs')
    modeling.add_argument('--python', help='Python of the optional modeler; otherwise its environment variable or current Python')
    modeling.add_argument('--esmfold-model', choices=['fast', 'full'], default='fast', help='ESMFold2 checkpoint; default: fast, single sequence')
    modeling.add_argument('--model-revision', default='main', help='Hugging Face checkpoint revision')
    modeling.add_argument('--device', choices=['auto', 'cpu', 'cuda'], default='auto', help='ESMFold2 device')

    fitting = subcommands.add_parser('parameterize', help='Develop new templates sequentially without Slurm')
    fitting.add_argument('--project', type=Path, required=True, help='Parameter-development project containing work/models')
    fitting.add_argument('--mode', choices=VALID_MODES, default=default_mode, help='Chemistry catalog to use (inferred if omitted)')
    fitting.add_argument('--names', nargs='+', help='Template names in execution order')

    check = subcommands.add_parser('check', help='Read-only protein PDB adequacy check')
    check.add_argument('pdb', type=Path)
    check.add_argument('--json', type=Path, help='Write a new machine-readable report')

    prepare = subcommands.add_parser('prepare', help='Repair initial heavy atoms with PDBFixer and assign histidines with PROPKA')
    prepare.add_argument('pdb', type=Path, help='Native protein-only PDB; supplied coordinates and residue states are preserved')
    prepare.add_argument('--output', type=Path, required=True, help='New directory for original.pdb, protein.pdb and preparation.log')
    prepare.add_argument('--ph', type=float, default=7.4, help='Initial histidine PROPKA pH (default: 7.4)')
    prepare.add_argument('--protonation', choices=['propka', 'fixed'], default='propka', help='Default: PROPKA assigns histidine charge; fixed retains supplied states')
    prepare.add_argument('--uniprot-record', type=Path, help='Optional local uniprot.json from fetch for intrachain disulfide verification')

    doctor = subcommands.add_parser('doctor', help='Report Python dependencies, bundled libraries, and optional external programs')
    doctor.add_argument('--json', action='store_true', help='Print the dependency report as JSON; write no files')

    run_parsers = {}
    for subname, fixed_mode, help_text in (
        ('cationize', 'cationize', 'Run progressive carboxyl amidation (cationization, +2 e/site)'),
        ('anionize', 'anionize', 'Run progressive amine succinylation (anionization, -2 e/site)'),
        ('run', default_mode, 'Create or resume a progressive supercharging run (--mode cationize|anionize)'),
    ):
        sub = subcommands.add_parser(subname, help=help_text, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
        _add_run_arguments(sub, fixed_mode=fixed_mode)
        run_parsers[subname] = sub
    mix = subcommands.add_parser(
        'mix',
        help='Combine cationization and anionization (alternate, cationize-first, or anionize-first)',
        description=(
            'Apply both cationization (+2 e/site on native carboxyls) and anionization (-2 e/site on native amines) '
            'to one protein (either alternating step by step or sequentially). Bivalent terminal residues '
            '(N-terminal Asp/Glu and C-terminal Lys) are excluded automatically so both site pools stay strictly '
            'disjoint. Note: EDC/ethylenediamine and succinic anhydride are not mutually orthogonal in a one-pot '
            'wet-lab reaction; already-modified residues and introduced arms are locked in silico.'
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    _add_mix_arguments(mix)
    command.run_parsers = run_parsers
    command.run_parser = run_parsers['run']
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


def _run_arguments(command, argv, args):
    run_parser = command.run_parsers[args.command]
    if args.config is not None:
        from .config import load_config
        choices = {action.dest: tuple(action.choices) for action in run_parser._actions if action.choices}
        choices.update(mode=VALID_MODES, force_field=_CHOICES['force_field'], protonation=('propka', 'fixed'))
        try:
            values = load_config(args.config, choices)
        except (OSError, ValueError) as exc:
            command.error(str(exc))
        if args.command in ('cationize', 'anionize'):
            if 'mode' in values and values['mode'] != args.command:
                command.error(f'Configuration specifies mode={values["mode"]!r}, conflicting with subcommand {args.command!r}')
            values['mode'] = args.command
        if args.pdb is not None:
            for key in ('pdb', 'topology', 'coordinates'):
                values.pop(key, None)
        elif args.topology is not None:
            values.pop('pdb', None)
        run_parser.set_defaults(**values)
        args = command.parse_args(argv)
    if args.mode is None:
        command.error('specify --mode cationize or --mode anionize (or use the `cationize` / `anionize` subcommand)')
    if (args.pdb is None) == (args.topology is None):
        command.error('supply exactly one of --pdb or --topology (or set it in --config)')
    if args.output is None:
        command.error('--output is required (or set output.directory in --config)')
    return args


def _resolve_platform(requested, output):
    if requested != 'auto':
        return requested
    marker = Path(output) / 'RUN.json'
    if marker.is_file():
        return json.loads(marker.read_text()).get('platform', 'CPU')
    from .minimization import fastest_platform
    chosen = fastest_platform()
    LOG.info('Platform auto selected %s', chosen)
    return chosen


def _resolve_threads(requested, platform, output):
    if requested != 'auto':
        return int(requested)
    marker = Path(output) / 'RUN.json'
    if marker.is_file():
        return int(json.loads(marker.read_text()).get('threads', 1))
    return min(8, os.cpu_count() or 1) if platform == 'CPU' else 1


def main(argv=None, *, prog: str = 'supercharge-protein', default_mode: str | None = None):
    command = parser(prog=prog, default_mode=default_mode)
    args = command.parse_args(argv)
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
    if args.command == 'parameterize':
        from .parameter_serial import run_serial
        logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')
        try:
            result = run_serial(args.project, args.names, mode=args.mode)
        except (ValueError, RuntimeError, OSError, ImportError) as exc:
            logging.error('%s', exc)
            return 1
        logging.info('Parameterization complete (%s): %s', result['mode'], ', '.join(result['completed']))
        return 0

    if args.command == 'mix':
        if (args.pdb is None) == (args.topology is None):
            command.error('supply exactly one of --pdb or --topology')
        if args.topology is not None and args.coordinates is None:
            command.error('--coordinates is required with --topology')
        if args.pdb is not None and args.coordinates is not None:
            command.error('--coordinates is only valid with --topology')
        logging.basicConfig(
            level=logging.DEBUG if args.verbose else logging.WARNING,
            format='%(levelname)s: %(message)s',
        )
        logging.getLogger().setLevel(logging.DEBUG if args.verbose else logging.WARNING)
        logging.getLogger('supercharge_protein').setLevel(logging.DEBUG if args.verbose else logging.INFO)
        try:
            from .dependencies import find_executable

            settings = installed_settings()
            project = _project_root(settings)
            field = args.force_field or settings.get('force_field', 'ff14SB')
            engine = args.engine or settings.get('engine', 'openmm')
            solver = args.solver or settings.get('solver', 'coulomb')
            binary = (args.apbs if solver == 'apbs' else args.pbsa) if solver != 'coulomb' else 'not-used'
            if solver != 'coulomb':
                binary = binary or find_executable(solver, project)
                saved = settings.get('executables', {}).get(solver)
                if not binary and saved and Path(saved).is_file():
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
                'Mixed run settings (%s): cationize=%s%%, anionize=%s%%; engine=%s (%s, %d threads); solver=%s; force field=%s; restraints=%s',
                args.order, args.cationize, args.anionize, engine, platform, threads, solver, field, args.restraint_atoms,
            )
            mix_cfg = MixConfig(
                output_dir=args.output,
                cationize_percent=args.cationize,
                anionize_percent=args.anionize,
                cationize_parameters_dir=cat_params,
                anionize_parameters_dir=ani_params,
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
                restraint_kcal_A2=args.restraint,
                restraint_atoms=args.restraint_atoms,
                tolerance_kcal_A=args.tolerance,
                max_iterations=args.max_iterations,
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
                relaxed_ranking=args.relaxed_ranking,
            )
            result = run_mix(mix_cfg)
        except (ValueError, RuntimeError, OSError, ImportError) as exc:
            logging.error('%s', exc)
            return 1
        LOG.info(
            'Complete [mixed/%s]: %d/%d carboxyls cationized, %d/%d amines anionized (charge %.1f -> %.1f e); stages %s',
            result['order'], result['cationized_groups'], result['total_carboxyl_groups'],
            result['anionized_groups'], result['total_amine_groups'],
            result['native_charge_e'], result['final_charge_e'], ', '.join(result['stages']),
        )
        return 0

    if args.init_config is not None:
        from .config import render_config, write_new
        target_mode = normalize_mode(args.mode or default_mode or 'cationize')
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

    args = _run_arguments(command, argv, args)
    mode = normalize_mode(args.mode)
    spec = mode_spec(mode)
    if args.topology is not None and args.coordinates is None:
        command.error('--coordinates is required with --topology')
    if args.pdb is not None and args.coordinates is not None:
        command.error('--coordinates is only valid with --topology')
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.WARNING,
        format='%(levelname)s: %(message)s',
    )
    logging.getLogger().setLevel(logging.DEBUG if args.verbose else logging.WARNING)
    logging.getLogger('supercharge_protein').setLevel(logging.DEBUG if args.verbose else logging.INFO)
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
                saved = settings.get('executables', {}).get(solver)
                if not binary and saved and Path(saved).is_file():
                    binary = saved
                if not binary:
                    raise ValueError(
                        f'{solver.upper()} was not found; install it separately (docs/OPTIONAL_SOFTWARE.md) '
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
            relaxed_ranking=args.relaxed_ranking, max_iterations=args.max_iterations,
            restraint_kcal_A2=args.restraint, restraint_atoms=args.restraint_atoms,
            tolerance_kcal_A=args.tolerance, force_field=field, engine=engine,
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
        try:
            result = run(config)
        finally:
            output = Path(args.output)
            if (output / 'RUN.json').is_file() and not (output / 'run.toml').exists():
                write_new(output / 'run.toml', run_toml_text)
    except (ValueError, RuntimeError, OSError, ImportError) as exc:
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
