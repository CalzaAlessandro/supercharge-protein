"""Unified progressive protein cationization and anionization workflow.

Each committed step contains the current structure, complete parameters,
PROPKA history and checked exports. Resume never changes a committed artifact.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, replace
from decimal import Decimal, InvalidOperation, ROUND_HALF_UP
import fcntl
import importlib.metadata
import importlib.util
import json
import logging
import numbers
import os
from pathlib import Path
import shutil
from types import SimpleNamespace

import numpy as np

from . import builder, catalog, checkpoints as _checkpoints, parameter_assignment, site_selection
from ._hashing import sha256_file as _sha
from ._placement import reproducible_placement
from .electrostatics import APBSConfig
from .modes import mode_spec, normalize_mode
from .potential_solvers import screened_coulomb, solve
from .sterics import RotatableBond, choose_rotamer, derive_rotations
from .topology import _REUSED_MAPS, inspect_structure, is_bivalent_terminal

LOG = logging.getLogger(__name__)
_VALIDATED = {'validated', 'reused_validated_HSA_template',
              'RESP_capped_Amber_and_OpenMM_validated'}

_json = _checkpoints.write_json
verify_artifacts = _checkpoints.verify_artifacts
_attempt_directory = _checkpoints.attempt_directory
_copy_artifact = _checkpoints.copy_artifact
_read_checkpoint = _checkpoints.read_checkpoint
_write_site_order = _checkpoints.write_site_order


class WorkflowError(RuntimeError):
    """A run cannot proceed without changing or repairing an explicit input."""


@dataclass(frozen=True)
class WorkflowConfig:
    output_dir: Path
    parameters_dir: Path
    mode: str = 'cationize'
    apbs: APBSConfig | None = None
    probe_radius_A: float | None = None
    topology_path: Path | None = None
    coordinates_path: Path | None = None
    pdb_path: Path | None = None
    percentages: tuple = (25, 50, 75, 100)
    sampling_spacing_A: float = 1.0
    keep_maps: bool = False
    platform: str = 'CPU'
    restraint_kcal_A2: float = 10.0
    restraint_atoms: str = 'backbone'
    tolerance_kcal_A: float = 0.1
    max_iterations: int = 20000
    beam_width: int = 8
    force_field: str = 'ff14SB'
    engine: str = 'openmm'
    engine_executable: str | None = None
    solver: str = 'coulomb'
    pbsa_nonlinear: bool = False
    protonation: str = 'propka'
    pH: float = 7.4
    formats: tuple = ('amber',)
    sphere_radius_A: float = 5.0
    threads: int = 1
    export_every_step: bool = False
    site_order_path: Path | None = None
    relaxed_ranking: bool = False
    companion_parameters_dir: Path | None = None
    mixed_parameters_dir: Path | None = None
    exclude_bivalent_termini: bool = False
    allow_mixed_templates: bool = False

    def resolved_mode(self) -> str:
        return normalize_mode(self.mode)

    def resolved_probe_radius(self) -> float:
        if self.probe_radius_A is not None:
            return float(self.probe_radius_A)
        return mode_spec(self.resolved_mode()).default_probe_radius

    def resolved_apbs(self) -> APBSConfig:
        return self.apbs if self.apbs is not None else APBSConfig(executable='not-used')

    def resolved_companion_parameters(self) -> Path | None:
        if self.companion_parameters_dir is not None:
            return Path(self.companion_parameters_dir).resolve()
        from .resources import companion_parameters
        return companion_parameters(self.parameters_dir, self.resolved_mode())

    def resolved_mixed_parameters(self) -> Path | None:
        if self.mixed_parameters_dir is not None:
            return Path(self.mixed_parameters_dir).resolve()
        from .resources import mixed_parameters
        return mixed_parameters(self.parameters_dir)


def stage_counts(total_groups: int, percentages=(25, 50, 75, 100)):
    """Sorted output labels/counts, including baseline; decimal ROUND_HALF_UP."""
    if isinstance(total_groups, bool) or not isinstance(total_groups, numbers.Integral) or total_groups < 0:
        raise ValueError('total_groups must be a nonnegative integer')
    parsed = []
    try:
        for value in percentages:
            percentage = Decimal(str(value))
            if not percentage.is_finite() or not 0 <= percentage <= 100 or percentage in parsed:
                raise ValueError('Percentages must be unique finite values between 0 and 100')
            parsed.append(percentage)
    except InvalidOperation as exc:
        raise ValueError('Invalid percentage') from exc
    parsed = sorted(set(parsed) | {Decimal(0)})
    return [(format(p.normalize(), 'f'), int((Decimal(int(total_groups)) * p / 100).quantize(Decimal(1), rounding=ROUND_HALF_UP))) for p in parsed]


def validate_inputs(config: WorkflowConfig):
    """Read-only validation/fingerprint, also guarding automatic run reuse."""
    mode = config.resolved_mode()
    spec = mode_spec(mode)
    probe_radius = config.resolved_probe_radius()
    paired = config.topology_path is not None and config.coordinates_path is not None
    if (config.topology_path is None) != (config.coordinates_path is None) or paired == (config.pdb_path is not None):
        raise ValueError('Supply topology plus coordinates, or one native PDB')
    if config.restraint_atoms not in {'backbone', 'heavy', 'none'}:
        raise ValueError("restraint_atoms must be 'backbone', 'heavy', or 'none'")
    for name, value in (
        ('probe_radius_A', probe_radius),
        ('sampling_spacing_A', config.sampling_spacing_A),
        ('sphere_radius_A', config.sphere_radius_A),
        ('tolerance_kcal_A', config.tolerance_kcal_A),
    ):
        if not np.isfinite(value) or value <= 0:
            raise ValueError(f'{name} must be finite and positive')
    if not np.isfinite(config.restraint_kcal_A2) or config.restraint_kcal_A2 < 0:
        raise ValueError('restraint_kcal_A2 must be finite and non-negative')
    if config.restraint_atoms != 'none' and config.restraint_kcal_A2 <= 0:
        raise ValueError(
            "restraint_k must be positive when restraint_atoms is 'backbone' or 'heavy' "
            '(use --restraint-atoms none for unrestrained minimization)'
        )
    if (isinstance(config.max_iterations, bool) or not isinstance(config.max_iterations, int) or config.max_iterations < 1
            or isinstance(config.beam_width, bool) or not isinstance(config.beam_width, int) or config.beam_width < 1):
        raise ValueError('Iteration count and beam width must be positive integers')
    if isinstance(config.threads, bool) or not isinstance(config.threads, int) or config.threads < 1:
        raise ValueError('Thread count must be a positive integer')
    labels = [label for label, _ in stage_counts(0, config.percentages)]
    replay = None
    if config.site_order_path is not None:
        replay = Path(config.site_order_path).resolve()
        if not replay.is_file():
            raise FileNotFoundError(replay)
        site_selection.read_site_order(replay)
    parameters = Path(config.parameters_dir).resolve()
    if not (parameters / 'manifest.json').is_file():
        raise FileNotFoundError(parameters / 'manifest.json')
    inputs = {}
    for name, value in [('topology', config.topology_path), ('coordinates', config.coordinates_path), ('pdb', config.pdb_path)]:
        if value is not None:
            path = Path(value).resolve()
            if not path.is_file():
                raise FileNotFoundError(path)
            inputs[name + '_path'], inputs[name + '_sha256'] = str(path), _sha(path)
    from .forcefields import profile
    profile(config.force_field)
    if config.engine not in {'openmm', 'amber', 'sander', 'pmemd'}:
        raise ValueError('Unknown minimization engine')
    if config.protonation not in {'propka', 'fixed'} or not np.isfinite(config.pH) or not 0 <= config.pH <= 14:
        raise ValueError('Choose propka/fixed protonation and a pH between 0 and 14')
    if not config.formats or set(config.formats) - {'amber', 'openmm', 'gromacs'}:
        raise ValueError('Choose amber, openmm and/or gromacs export formats')
    if config.protonation == 'propka' and importlib.util.find_spec('propka') is None:
        raise WorkflowError('PROPKA is required; run the private installer or explicitly choose --protonation fixed')
    engine_binary = None
    if config.engine != 'openmm':
        from .minimization import amber_executable
        engine_binary = amber_executable(config.engine, config.engine_executable)

    impl_files = [
        'workflow.py', 'modes.py', 'checkpoints.py', 'topology.py', 'sterics.py',
        'builder.py', 'openmm_backend.py', 'catalog.py', 'off.py',
        'forcefields.py', 'parameter_assignment.py', 'minimization.py', 'exports.py',
        'amber_bundle.py', 'protonation.py', 'native_states.py', 'preflight.py',
        'gromacs_export.py', 'residue_library.py', '_hashing.py', '_placement.py',
        'site_selection.py', 'resources.py', 'dependencies.py',
        'electrostatics.py', 'potential_solvers.py', 'initial_histidines.py',
    ]
    signature = dict(
        schema_version=2,
        mode=mode,
        inputs=inputs,
        parameters_dir=str(parameters),
        parameter_bundle_sha256={
            p.name: _sha(p) for p in sorted(parameters.iterdir())
            if p.is_file() and p.suffix in {'.lib', '.json', '.xml', '.csv', '.frcmod'}
        },
        native_forcefield_sha256=_native_field_hashes(config.force_field),
        percentages=labels,
        probe_radius_A=float(probe_radius),
        sampling_spacing_A=float(config.sampling_spacing_A),
        sphere_radius_A=float(config.sphere_radius_A),
        platform=config.platform,
        threads=config.threads,
        export_every_step=config.export_every_step,
        restraint_kcal_A2=config.restraint_kcal_A2,
        restraint_atoms=config.restraint_atoms,
        tolerance_kcal_A=config.tolerance_kcal_A,
        max_iterations=config.max_iterations,
        beam_width=config.beam_width,
        force_field=config.force_field,
        engine=config.engine,
        engine_executable=engine_binary,
        engine_sha256=_sha(engine_binary) if engine_binary else None,
        protonation=config.protonation,
        pH=config.pH,
        formats=list(config.formats),
        dependency_versions={name: _version(name) for name in ('openmm', 'parmed', 'propka', 'numpy', 'scipy')},
    )
    if spec.uses_electrostatics:
        if config.solver not in {'apbs', 'pbsa', 'coulomb'}:
            raise ValueError('Unknown electrostatic solver')
        apbs_cfg = config.resolved_apbs()
        if config.solver == 'pbsa' and apbs_cfg.spacing_A > 1.4:
            raise ValueError('PBSA ipb=2 requires grid spacing no larger than its 1.4 A solvent probe')
        executable = shutil.which(str(apbs_cfg.executable)) if config.solver != 'coulomb' else None
        if config.solver != 'coulomb' and executable is None:
            raise WorkflowError(f'{config.solver.upper()} executable is unavailable: {apbs_cfg.executable}')
        settings = asdict(apbs_cfg)
        settings['executable'] = str(Path(executable).resolve()) if executable else None
        signature.update(
            apbs=settings,
            apbs_sha256=_sha(executable) if executable else None,
            keep_maps=config.keep_maps,
            solver=config.solver,
            pbsa_nonlinear=config.pbsa_nonlinear,
            site_selection=dict(
                rule=site_selection.SITE_RULES['cationize'],
                tolerance_kBT=site_selection.TOLERANCE_KBT,
                window_A=site_selection.WINDOW_A,
                ranking='relaxed' if config.relaxed_ranking else 'planned',
                replay_order_sha256=_sha(replay) if replay else None,
            ),
        )
    else:
        signature['site_selection'] = dict(
            rule=site_selection.SITE_RULES['anionize'],
            tolerance=site_selection.TOLERANCE,
            window_A=site_selection.WINDOW_A,
            ranking='relaxed' if config.relaxed_ranking else 'planned',
            replay_order_sha256=_sha(replay) if replay else None,
        )
    comp = config.resolved_companion_parameters()
    if comp is not None:
        if not (comp / 'manifest.json').is_file():
            raise FileNotFoundError(comp / 'manifest.json')
        signature['companion_parameters_dir'] = str(comp)
        signature['companion_parameter_bundle_sha256'] = {
            p.name: _sha(p) for p in sorted(comp.iterdir())
            if p.is_file() and p.suffix in {'.lib', '.json', '.xml', '.csv', '.frcmod'}
        }
    mp = config.resolved_mixed_parameters()
    if mp is not None:
        if not (mp / 'manifest.json').is_file():
            raise FileNotFoundError(mp / 'manifest.json')
        signature['mixed_parameters_dir'] = str(mp)
        signature['mixed_parameter_bundle_sha256'] = {
            p.name: _sha(p) for p in sorted(mp.iterdir())
            if p.is_file() and p.suffix in {'.lib', '.json', '.xml', '.csv', '.frcmod'}
        }
    if config.exclude_bivalent_termini:
        signature['exclude_bivalent_termini'] = True
    if config.allow_mixed_templates:
        signature['allow_mixed_templates'] = True
    signature['implementation_sha256'] = {name: _sha(Path(__file__).with_name(name)) for name in impl_files}
    output = Path(config.output_dir)
    if output.is_symlink():
        raise WorkflowError('Output directories must not be symlinks')
    if output.exists():
        marker = output / 'RUN.json'
        if not output.is_dir() or not marker.is_file() or marker.is_symlink():
            raise WorkflowError('Existing output is not a recognized committed run; use a new directory')
        if json.loads(marker.read_text()) != signature:
            raise WorkflowError('Existing run inputs or settings differ; use a new output directory')
    return signature


def _version(name):
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return 'not installed'


def _native_field_hashes(force_field):
    from .forcefields import data_directory, profile
    try:
        directory = data_directory()
    except ImportError:
        return {'runtime': 'OpenMM not installed'}
    return {name: _sha(directory / name) for name in (profile(force_field)['xml'], 'implicit/gbn2.xml')}


def require_validated_template(parameters_dir, candidate):
    """Validate exactly the selected target; pending candidates are never skipped."""
    directory = Path(parameters_dir)
    manifest = json.loads((directory / 'manifest.json').read_text())
    name = candidate.target_spec['name']
    entries = [entry for entry in manifest.get('templates', []) if entry.get('name') == name]
    entry = entries[0] if len(entries) == 1 else {}
    status = entry.get('status', 'missing or ambiguous manifest entry')
    if status not in _VALIDATED:
        raise WorkflowError(f'Selected site {candidate.candidate_id} requires {name}; template status: {status}')
    for field in ('parent', 'context', 'modified_groups'):
        if entry.get(field) != candidate.target_spec.get(field):
            raise WorkflowError(f'Selected site {candidate.candidate_id}: {name} manifest chemistry differs')
    library = directory / (name + '.lib')
    if not library.is_file() or library.is_symlink() or not entry.get('library_sha256') or _sha(library) != entry['library_sha256']:
        raise WorkflowError(f'Selected site {candidate.candidate_id}: {name} library missing or hash mismatch')
    return library


def _active_modified_count(info, mode: str) -> int:
    resolved = normalize_mode(mode)
    total = 0
    for residue in info.residues:
        if residue.source_mode == resolved:
            total += len(residue.modified_groups)
        elif residue.source_mode == 'mixed':
            total += 1
    return total


def _other_modified_count(info, mode: str) -> int:
    resolved = normalize_mode(mode)
    total = 0
    for residue in info.residues:
        if residue.source_mode == 'mixed':
            total += 1
        elif residue.source_mode is not None and residue.source_mode != resolved:
            total += len(residue.modified_groups)
    return total


def _used_templates(info, parameters_dir, mode='cationize', *, companion_dir=None, mixed_dir=None):
    resolved_mode = normalize_mode(mode)
    from .resources import companion_parameters, mixed_parameters
    other_dir = Path(companion_dir).resolve() if companion_dir is not None else None
    mix_dir = Path(mixed_dir).resolve() if mixed_dir is not None else None
    seen = {}
    for residue in info.residues:
        if not residue.source_spec:
            continue
        owner_mode = residue.source_mode or resolved_mode
        name = residue.source_spec['name']
        key = (owner_mode, name)
        if key in seen:
            continue
        if owner_mode == resolved_mode:
            lib_dir = Path(parameters_dir)
        elif owner_mode == 'mixed':
            if mix_dir is None:
                mix_dir = mixed_parameters(parameters_dir)
            if mix_dir is None:
                raise WorkflowError(f'Missing mixed residue library required for existing residue {name}')
            lib_dir = mix_dir
        else:
            if other_dir is None:
                other_dir = companion_parameters(parameters_dir, resolved_mode)
            if other_dir is None:
                raise WorkflowError(f'Missing {owner_mode} residue library required for existing residue {name}')
            lib_dir = other_dir
        lib_path = require_validated_template(
            lib_dir,
            SimpleNamespace(candidate_id=f'existing:{owner_mode}:{name}', target_spec=catalog.by_name(name, mode=owner_mode)),
        )
        seen[key] = lib_path
    return seen


def _normalize_labels(structure):
    disulfide = {id(atom.residue) for bond in structure.bonds
                 if bond.atom1.name == bond.atom2.name == 'SG'
                 for atom in (bond.atom1, bond.atom2)}
    truncated = {}
    for residue in structure.residues:
        raw_chain = str(residue.chain or '').strip()
        if raw_chain:
            short = raw_chain[0]
            if short in truncated and truncated[short] != raw_chain:
                raise WorkflowError(
                    f'PDB chain IDs {truncated[short]!r} and {raw_chain!r} collide under 1-character PDB truncation'
                )
            truncated[short] = raw_chain
        if raw_chain and len(raw_chain) > 1:
            residue.chain = raw_chain[0]
        if residue.insertion_code and len(str(residue.insertion_code).strip()) > 1:
            residue.insertion_code = ''
        if residue.name == 'HIS':
            hydrogens = {atom.name for atom in residue.atoms} & {'HD1', 'HE2'}
            if not hydrogens:
                raise WorkflowError('HIS needs explicit HD1/HE2 hydrogens or a declared HID/HIE/HIP state')
            residue.name = 'HIP' if len(hydrogens) == 2 else 'HID' if 'HD1' in hydrogens else 'HIE'
        if residue.name == 'CYS' and id(residue) in disulfide:
            residue.name = 'CYX'
    return structure


def _repair_bad_xh_bonds(typed, parameters, force_field, *, mode='cationize'):
    from openmm import Context, LocalEnergyMinimizer, Platform, VerletIntegrator, unit
    from openmm.app import CutoffNonPeriodic
    from .forcefields import load_forcefield

    if not typed.bonds:
        return typed
    xyz = np.asarray(typed.coordinates, dtype=float)
    xh_pairs = np.array(
        [(b.atom1.idx, b.atom2.idx) for b in typed.bonds
         if b.atom1.atomic_number == 1 or b.atom2.atomic_number == 1],
        dtype=int,
    )
    if not len(xh_pairs):
        return typed
    dists = np.linalg.norm(xyz[xh_pairs[:, 0]] - xyz[xh_pairs[:, 1]], axis=1)
    bad = (dists < 0.65) | (dists > 1.50)
    if not np.any(bad):
        return typed
    LOG.warning(
        'Detected %d distorted X-H bond(s) after hydrogen placement (min %.3f A, max %.3f A); '
        'running deterministic H-only local relaxation with heavy atoms fixed',
        int(np.sum(bad)), float(np.min(dists[bad])), float(np.max(dists[bad])),
    )
    ff = load_forcefield(parameters, force_field, implicit=False, names=[], mode=mode)
    local_system = ff.createSystem(
        typed.topology,
        nonbondedMethod=CutoffNonPeriodic,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=None,
        rigidWater=False,
        removeCMMotion=False,
    )
    heavy_mask = np.array([a.atomic_number != 1 for a in typed.atoms], dtype=bool)
    for i in np.flatnonzero(heavy_mask):
        local_system.setParticleMass(int(i), 0.0)
    integrator = VerletIntegrator(0.001 * unit.picoseconds)
    try:
        platform = Platform.getPlatformByName('CPU')
        properties = {'Threads': '1'}
    except Exception:
        platform = Platform.getPlatformByName('Reference')
        properties = {}
    context = Context(local_system, integrator, platform, properties)
    try:
        context.setPositions(xyz * unit.angstrom)
        LocalEnergyMinimizer.minimize(context, 10.0 * unit.kilojoules_per_mole / unit.nanometer, 500)
        new_xyz = np.asarray(
            context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom),
            dtype=float,
        )
    finally:
        del context, integrator
    if not np.allclose(new_xyz[heavy_mask], xyz[heavy_mask], atol=1e-6, rtol=0.0):
        raise WorkflowError('Hydrogen-only local repair moved heavy-atom coordinates')
    new_xyz[heavy_mask] = xyz[heavy_mask]
    typed.coordinates = new_xyz
    return typed


def _pdb_structure(path, parameters, force_field='ff14SB', pH=7.4, *,
                   allow_automatic_histidines=False, pdb_report=None, mode='cationize'):
    raw = []
    last = None
    supported = set(catalog.CANONICAL_PARENTS) | {spec['parent'] for spec in catalog.templates(mode)} | {'HIS'}
    for line in Path(path).read_text().splitlines():
        if line.startswith(('ATOM  ', 'HETATM')):
            if line[16:17].strip():
                raise WorkflowError('PDB alternate locations must be resolved before use')
            key = line[21:27]
            if key != last:
                original = line[17:20].strip()
                if original not in supported or original in {'CYM'}:
                    raise WorkflowError(f'Unsupported native PDB state {original}; use a prepared parameterized topology')
                raw.append(original)
                last = key
    import parmed
    from openmm.app import Modeller, PDBFile
    from .forcefields import load_forcefield
    pdb = PDBFile(str(path))
    if pdb_report is None:
        from .preflight import check_pdb
        pdb_report = check_pdb(path)
    _verify_declared_disulfides(pdb, pdb_report)
    residues = list(pdb.topology.residues())
    if len(raw) != len(residues):
        raise WorkflowError('PDB residue identities are ambiguous; provide one resolved model')
    variants = []
    for residue, original in zip(residues, raw):
        names = {atom.name for atom in residue.atoms()}
        if original in {'HID', 'HIE', 'HIP'}:
            if (original == 'HID' and 'HE2' in names) or (original == 'HIE' and 'HD1' in names):
                raise WorkflowError('Declared histidine state contradicts its explicit ring hydrogens')
            variants.append(original)
        elif residue.name == 'HIS':
            present = names & {'HD1', 'HE2'}
            if not present:
                if not allow_automatic_histidines:
                    raise WorkflowError('Ambiguous HIS protonation; use prepare for initial PROPKA assignment or provide HID/HIE/HIP labels')
                variants.append(None)
            else:
                variants.append('HIP' if len(present) == 2 else 'HID' if 'HD1' in present else 'HIE')
        else:
            if original == 'CYX':
                sulfur = next((atom for atom in residue.atoms() if atom.name == 'SG'), None)
                if sulfur is None or not any(sulfur in (a, b) and a.name == b.name == 'SG' for a, b in pdb.topology.bonds()):
                    raise WorkflowError('A declared CYX PDB residue has no SG-SG bond')
            variants.append(None)
    modeller = Modeller(pdb.topology, pdb.positions)
    with reproducible_placement() as platform:
        modeller.addHydrogens(load_forcefield(parameters, force_field, names=[], mode=mode), pH=pH, variants=variants, platform=platform)
    structure = parmed.openmm.load_topology(modeller.topology, xyz=modeller.positions)
    for residue, variant in zip(structure.residues, variants):
        if variant:
            residue.name = variant
    structure = _normalize_labels(structure)
    typed, system = parameter_assignment.parameterize(structure, parameters, force_field=force_field, names=[], mode=mode)
    typed = _repair_bad_xh_bonds(typed, parameters, force_field, mode=mode)
    return typed, system


def _verify_declared_disulfides(pdb, report):
    observed = {tuple(sorted((a.residue.index + 1, b.residue.index + 1))) for a, b in pdb.topology.bonds()
                if a.name == b.name == 'SG'}
    for declaration in report.get('ssbond_declarations', []):
        pair = tuple(sorted(declaration.get('residue_ordinals', [])))
        if len(pair) != 2 or pair not in observed:
            raise WorkflowError(f'Declared disulfide {pair} is absent from the prepared graph; review its SG coordinates/connectivity')


def _load_topology_and_coordinates(topology_path, coordinates_path):
    import parmed
    from openmm import XmlSerializer, unit
    from openmm.app import PDBFile
    top_path = Path(topology_path)
    crd_path = Path(coordinates_path)
    if top_path.suffix.lower() == '.xml':
        system = XmlSerializer.deserialize(top_path.read_text())
        if crd_path.suffix.lower() == '.json':
            data = json.loads(crd_path.read_text())
            if 'graph' in data and isinstance(data['graph'], dict):
                graph = data['graph']
                untyped = parmed.Structure()
                for source in graph['residues']:
                    residue = parmed.Residue(
                        source['name'], source['source_number'], chain=source.get('chain', ''),
                        insertion_code=source.get('insertion_code', ''), segid=source.get('segid', ''),
                        list=untyped.residues,
                    )
                    untyped.residues.append(residue)
                masses = data.get('masses') or [0.0] * len(graph['atoms'])
                for atom, mass in zip(graph['atoms'], masses):
                    created = parmed.Atom(name=atom['name'], atomic_number=atom['atomic_number'], mass=mass)
                    untyped.residues[atom['residue']].add_atom(created)
                    untyped.atoms.append(created)
                for edge in graph['bonds']:
                    i, j = edge[0], edge[1]
                    order = edge[2] if len(edge) > 2 else 1.0
                    untyped.bonds.append(parmed.Bond(untyped.atoms[i], untyped.atoms[j], order=order))
                structure = parmed.openmm.load_topology(
                    untyped.topology, system, xyz=np.array(graph['coordinates_A']) * unit.angstrom
                )
                for source, residue in zip(graph['residues'], structure.residues):
                    residue.name = source['name']
                    residue.number = source['source_number']
                    residue.chain = source.get('chain', '')
                    residue.insertion_code = source.get('insertion_code', '')
                    residue.segid = source.get('segid', '')
                    residue.ter = bool(source.get('declared_ter', source.get('ter', False)))
                return structure
            elif 'coordinates_A' in data and 'atoms' in data:
                pdb_candidate = crd_path.with_name('protein.pdb')
                if pdb_candidate.is_file():
                    pdb = PDBFile(str(pdb_candidate))
                    return parmed.openmm.load_topology(
                        pdb.topology, system, xyz=np.array(data['coordinates_A']) * unit.angstrom
                    )
                untyped = parmed.Structure()
                res_map = {}
                for atom in data['atoms']:
                    r_idx = int(atom['residue_index'])
                    if r_idx not in res_map:
                        res = parmed.Residue(atom['residue'], r_idx + 1, chain='A', list=untyped.residues)
                        untyped.residues.append(res)
                        res_map[r_idx] = res
                    created = parmed.Atom(name=atom['name'], atomic_number=int(atom['atomic_number']))
                    res_map[r_idx].add_atom(created)
                    untyped.atoms.append(created)
                for i, j in data.get('bonds', []):
                    untyped.bonds.append(parmed.Bond(untyped.atoms[int(i)], untyped.atoms[int(j)], order=1.0))
                return parmed.openmm.load_topology(
                    untyped.topology, system, xyz=np.array(data['coordinates_A']) * unit.angstrom
                )
            raise WorkflowError(f'Unsupported JSON coordinate format in {crd_path}')
        elif crd_path.suffix.lower() in {'.pdb', '.ent'}:
            pdb = PDBFile(str(crd_path))
            return parmed.openmm.load_topology(pdb.topology, system, xyz=pdb.positions)
        else:
            loaded_crd = parmed.load_file(str(crd_path))
            if hasattr(loaded_crd, 'topology') and len(getattr(loaded_crd, 'atoms', [])) == system.getNumParticles():
                return parmed.openmm.load_topology(
                    loaded_crd.topology, system, xyz=np.asarray(loaded_crd.coordinates) * unit.angstrom
                )
            raise WorkflowError('OpenMM XML topology requires a coordinate file with residue/atom topology (.pdb, .gro or state.json)')
    try:
        return parmed.load_file(str(top_path), xyz=str(crd_path))
    except Exception:
        structure = parmed.load_file(str(top_path))
        crd = parmed.load_file(str(crd_path))
        coords = getattr(crd, 'coordinates', None)
        if coords is None:
            raise
        structure.coordinates = np.asarray(coords)
        return structure


def _inspect(structure, config: WorkflowConfig):
    return inspect_structure(
        structure,
        mode=config.resolved_mode(),
        exclude_bivalent_termini=config.exclude_bivalent_termini,
        allow_mixed_templates=config.allow_mixed_templates,
    )


def _initial_structure(config: WorkflowConfig, *, pdb_report=None):
    mode = config.resolved_mode()
    if config.pdb_path is not None:
        return _pdb_structure(config.pdb_path, config.parameters_dir, config.force_field, config.pH,
                              pdb_report=pdb_report, mode=mode)
    companion = config.resolved_companion_parameters()
    mixed_dir = config.resolved_mixed_parameters()
    structure = _normalize_labels(_load_topology_and_coordinates(config.topology_path, config.coordinates_path))
    typed, system = parameter_assignment.parameterize(
        structure, config.parameters_dir, force_field=config.force_field,
        mode=mode, extra_folder=companion, mixed_folder=mixed_dir,
    )
    info = _inspect(typed, config)
    _used_templates(info, config.parameters_dir, mode=mode, companion_dir=companion, mixed_dir=mixed_dir)
    return typed, system


def _native_reference(info, mode='backbone'):
    if mode == 'none':
        return {}
    if mode == 'heavy':
        return {
            f'{residue.ordinal}|{name}': info.coordinates[index].tolist()
            for residue in info.residues
            for name, index in residue.native_atom_indices.items()
            if info.atoms[index].atomic_number != 1
        }
    return {f'{residue.ordinal}|{name}': info.coordinates[index].tolist()
            for residue in info.residues for name, index in residue.native_atom_indices.items()
            if name in {'N', 'CA', 'C', 'O', 'OXT', 'SG'} and index in info.protected_atoms}


def _restraint_indices(info, mode='backbone', reference=None):
    if mode == 'none':
        return ()
    if mode == 'heavy':
        return tuple(sorted(
            index
            for residue in info.residues
            for name, index in residue.native_atom_indices.items()
            if info.atoms[index].atomic_number != 1
            and (reference is None or f'{residue.ordinal}|{name}' in reference)
        ))
    return tuple(sorted(
        index
        for residue in info.residues
        for name, index in residue.native_atom_indices.items()
        if name in {'N', 'CA', 'C', 'O', 'OXT', 'SG'} and index in info.protected_atoms
    ))


def _reference_positions(info, reference):
    positions = info.coordinates.copy()
    for residue in info.residues:
        for name, index in residue.native_atom_indices.items():
            key = f'{residue.ordinal}|{name}'
            if key in reference:
                positions[index] = reference[key]
    return positions


def inherited_atom_map(structure, residue_state, template, target_spec, *, mode='cationize'):
    """Map retained heavy atoms and every unchanged attached hydrogen explicitly."""
    resolved_mode = normalize_mode(mode)
    old = {atom.name: atom for atom in structure.residues[residue_state.ordinal - 1].atoms}
    product = {atom.name: atom for atom in template.atoms}
    roles = _REUSED_MAPS.get(target_spec.get('reused_from'), {}) if resolved_mode == 'cationize' else {}
    mapping = {}
    for native, index in residue_state.native_atom_indices.items():
        atom = structure.atoms[index]
        target = roles.get(native, native)
        if atom.atomic_number != 1 and target in product:
            mapping[atom.name] = target
    # Legacy ASX (reused from NSL) -> canonical ASM maps the already-cationized EDA tail 1-to-1.
    if residue_state.canonical_name == 'ASX' and target_spec.get('name') == 'ASM':
        for old_tail, new_tail in (('N2', 'S1'), ('C5', 'S2'), ('C6', 'S3'), ('N3', 'S4')):
            if old_tail in old and new_tail in product:
                mapping[old_tail] = new_tail
    old_graph = {name: set() for name in old}
    new_graph = {name: set() for name in product}
    target_residue = structure.residues[residue_state.ordinal - 1]
    seen_bonds = set()
    for atom in target_residue.atoms:
        for bond in atom.bonds:
            bid = id(bond)
            if bid in seen_bonds:
                continue
            seen_bonds.add(bid)
            if bond.atom1.residue is target_residue and bond.atom2.residue is target_residue:
                if bond.atom1.name in old and bond.atom2.name in old:
                    old_graph[bond.atom1.name].add(bond.atom2.name)
                    old_graph[bond.atom2.name].add(bond.atom1.name)
    for bond in template.bonds:
        new_graph[bond.atom1.name].add(bond.atom2.name)
        new_graph[bond.atom2.name].add(bond.atom1.name)
    for source, target in list(mapping.items()):
        before = sorted(name for name in old_graph[source] if old[name].atomic_number == 1)
        after = sorted(name for name in new_graph[target] if product[name].atomic_number == 1)
        if resolved_mode == 'anionize':
            # Acylated nitrogen loses hydrogens (sp3 amine -> planar sp2 amide); builder places amide H cleanly.
            if len(after) > len(before) or (len(after) < len(before) and old[source].atomic_number != 7):
                raise WorkflowError(f'Inherited atom {source} changes attached hydrogen count')
            if len(after) < len(before):
                continue
        elif len(before) != len(after):
            raise WorkflowError(f'Inherited atom {source} changes attached hydrogen count')
        same = sorted(set(before) & set(after))
        mapping.update((name, name) for name in same)
        mapping.update(zip([name for name in before if name not in same], [name for name in after if name not in same]))
    return mapping


def _rotatable_bonds(structure, info, ordinal):
    members = set(info.residues[ordinal - 1].atom_indices)
    target_residue = structure.residues[ordinal - 1]
    local_nodes = set(members)
    local_edges = []
    seen_local = set()
    res_bonds = []
    for atom in target_residue.atoms:
        for bond in atom.bonds:
            bid = id(bond)
            if bid in seen_local:
                continue
            seen_local.add(bid)
            i, j = bond.atom1.idx, bond.atom2.idx
            local_nodes.add(i)
            local_nodes.add(j)
            local_edges.append((i, j))
            res_bonds.append(bond)
    ordered_nodes = sorted(local_nodes)
    remap = {old: new for new, old in enumerate(ordered_nodes)}
    remapped_bonds = [(remap[i], remap[j]) for i, j in local_edges]
    local_graph = [set() for _ in ordered_nodes]
    for i, j in local_edges:
        local_graph[remap[i]].add(remap[j])
        local_graph[remap[j]].add(remap[i])
    local_residue_ids = [str(info.atoms[old].residue_ordinal) for old in ordered_nodes]
    local_protected = {remap[i] for i in info.protected_atoms if i in remap}
    local_disulfides = tuple(
        (remap[i], remap[j]) for i, j in info.disulfide_bonds if i in remap and j in remap
    )
    axes = []
    for bond in res_bonds:
        i, j = bond.atom1.idx, bond.atom2.idx
        if i not in members or j not in members or min(bond.atom1.atomic_number, bond.atom2.atomic_number) == 1 or float(bond.order) > 1.1:
            continue
        if {bond.atom1.atomic_number, bond.atom2.atomic_number} == {6, 7}:
            carbon = i if bond.atom1.atomic_number == 6 else j
            rc = remap[carbon]
            if (any(info.atoms[ordered_nodes[k]].atomic_number == 8 for k in local_graph[rc])
                    or sum(info.atoms[ordered_nodes[k]].atomic_number == 7 for k in local_graph[rc]) >= 2):
                continue
        for base, tip in ((i, j), (j, i)):
            try:
                derive_rotations(remapped_bonds, [RotatableBond(remap[base], remap[tip])], local_residue_ids,
                                 protected_atoms=local_protected,
                                 disulfide_bonds=local_disulfides)
            except ValueError:
                continue
            axes.append(RotatableBond(base, tip))
            break
    return sorted(axes, key=lambda axis: (axis.base, axis.tip))


def _geometry(info):
    if not info.bonds:
        return dict(min_bond_A=None, max_bond_A=None)
    edges = np.asarray(info.bonds, dtype=int)
    distances = np.linalg.norm(info.coordinates[edges[:, 0]] - info.coordinates[edges[:, 1]], axis=1)
    min_d = float(np.min(distances))
    max_d = float(np.max(distances))
    if min_d < 0.6 or max_d > 2.5:
        bad = np.flatnonzero((distances < 0.6) | (distances > 2.5))[:8]
        details = ', '.join(
            f'{info.atoms[edges[k, 0]].residue_name} '
            f'{info.residues[info.atoms[edges[k, 0]].residue_ordinal - 1].chain_id}:'
            f'{info.residues[info.atoms[edges[k, 0]].residue_ordinal - 1].original_id or info.atoms[edges[k, 0]].residue_ordinal} '
            f'{info.atoms[edges[k, 0]].name}-{info.atoms[edges[k, 1]].name}={distances[k]:.3f} A'
            for k in bad
        )
        raise WorkflowError(f'Invalid covalent geometry after placement/minimization: {details}')
    return dict(min_bond_A=min_d, max_bond_A=max_d)


def _vacuum_system(structure, parameters_dir, force_field, *, mode='cationize', extra_folder=None, mixed_folder=None):
    assigned = getattr(structure, '_supercharge_assignment', None)
    if assigned and assigned['force_field'] == force_field and not assigned['implicit_GBn2'] and assigned.get('mode') == mode:
        return structure, structure._supercharge_system
    return parameter_assignment.parameterize(
        structure, parameters_dir, force_field=force_field, mode=mode,
        extra_folder=extra_folder, mixed_folder=mixed_folder,
    )


def _save_checkpoint(structure, system, directory, metadata, *,
                     formats=None, force_field='ff14SB', audit_directory=None, preflight=None, mode='cationize'):
    return _checkpoints.save_checkpoint(
        structure, system, directory, metadata,
        formats=formats, force_field=force_field,
        audit_directory=audit_directory, preflight=preflight,
        vacuum_fn=_vacuum_system, mode=mode,
    )


def _export_stage(root, label, checkpoint, metadata):
    return _checkpoints.export_stage(root, label, checkpoint, metadata, copy_fn=_copy_artifact)


def _minimize(structure, config: WorkflowConfig, reference_positions, directory=None, *, restraint_indices=None, reference=None):
    from .minimization import minimize
    mode = config.resolved_mode()
    indices = _restraint_indices(_inspect(structure, config), config.restraint_atoms, reference=reference) if restraint_indices is None else restraint_indices
    return minimize(
        structure, config.parameters_dir, force_field=config.force_field, engine=config.engine,
        executable=config.engine_executable, directory=directory, reference_positions=reference_positions,
        restraint_kcal_A2=config.restraint_kcal_A2, tolerance_kcal_A=config.tolerance_kcal_A,
        max_iterations=config.max_iterations, platform=config.platform, threads=config.threads,
        restraint_indices=indices, mode=mode,
        extra_folder=config.resolved_companion_parameters(),
        mixed_folder=config.resolved_mixed_parameters(),
    )


def _checkpoint_protonation(protonation):
    if protonation.get('mode') == 'fixed':
        return protonation
    history = protonation.get('history', {})
    summary = dict(
        mode=protonation.get('mode'),
        pH=protonation.get('pH'),
        proposed_native_states=history.get('proposed_native_states', {}),
        applicable_native_states=history.get('applicable_native_states', {}),
        has_unsupported_proposals=history.get('has_unsupported_proposals', False),
        policy_file='protonation/POLICY.json',
        history=dict(proposed_native_states=history.get('proposed_native_states', {})),
    )
    if 'state_changes' in protonation:
        summary['state_changes'] = protonation['state_changes']
    return summary


def _protonate(structure, directory, config: WorkflowConfig, reference, previous=None):
    mode = config.resolved_mode()
    spec = mode_spec(mode)
    if config.protonation == 'fixed':
        return structure, dict(mode='fixed', history={})
    LOG.info('Checking native protonation with PROPKA at pH %.2f; %s remain %+d',
             config.pH, spec.fixed_group_label, spec.fixed_group_charge)
    from .protonation import audit
    from .native_states import apply_native_states, supported_native_contexts
    directory = Path(directory)
    contexts = supported_native_contexts(config.force_field)
    record = audit(structure, directory / 'before', previous_proposals=previous, pH=config.pH,
                   supported_native_states=set(contexts), mode=mode)
    info = _inspect(structure, config)
    changes = dict(record['applicable_native_states'])
    for ordinal, state in list(changes.items()):
        if info.residues[int(ordinal) - 1].context not in contexts[state]:
            del changes[ordinal]
            for decision in record['decisions']:
                if str(decision['residue_ordinal']) == ordinal:
                    decision.update(status='held_unsupported_context',
                                    reason=f'{config.force_field} has no matching native terminal/context template for {state}')
            record['has_unsupported_proposals'] = True
    record['applicable_native_states'] = changes
    disk_record = {k: v for k, v in record.items() if k != 'mapping'}
    policy_disk = dict(mode='propka', pH=config.pH, before=disk_record, history_same_as='before')
    result = dict(mode='propka', pH=config.pH, before=disk_record, history=disk_record)
    if changes:
        LOG.info('PROPKA: rebuilding native states %s, then minimizing again', changes)
        structure, _, applied = apply_native_states(
            structure, changes, config.parameters_dir,
            force_field=config.force_field, mode=mode,
            extra_folder=config.resolved_companion_parameters(),
            mixed_folder=config.resolved_mixed_parameters(),
        )
        current = _inspect(structure, config)
        structure, minimum = _minimize(
            structure, config, _reference_positions(current, reference), directory / 'rebuild_minimum',
            reference=reference,
        )
        after = audit(structure, directory / 'after', previous_proposals=None, pH=config.pH,
                      supported_native_states=set(contexts), mode=mode)
        after_disk = {k: v for k, v in after.items() if k != 'mapping'}
        result.update(state_changes=applied, rebuild_minimization=minimum, after=after_disk, history=after_disk)
        policy_disk = result
    held = [
        d for d in result['history']['decisions']
        if d['status'].startswith('held_unsupported')
        or d['status'] in {'held_modified_template', 'held_unmapped_group'}
    ]
    if held:
        LOG.warning('PROPKA: %d proposals retained because their fitted/native template is unavailable; see protonation/POLICY.json', len(held))
    directory.mkdir(parents=True, exist_ok=True)
    _json(directory / 'POLICY.json', policy_disk, compact=True)
    return structure, result


_MBONDI2_RADII = {1: 1.2, 6: 1.7, 7: 1.55, 8: 1.5, 15: 1.85, 16: 1.8}


def _assign_plan_residue_params(replaced, residx, parameters_dir, force_field, *, mode='cationize'):
    import parmed as pmd
    from .forcefields import load_forcefield

    residue = replaced.residues[residx]
    target_name = residue.name
    try:
        ff = load_forcefield(parameters_dir, force_field, implicit=False, names=[target_name], mode=mode)
        nb_gen = next(g for g in ff._forces if type(g).__name__ == 'NonbondedGenerator')
        ft = ff._templates[target_name]
    except Exception:
        return None
    n_bonded_h = set()
    for atom in residue.atoms:
        if atom.atomic_number == 7:
            for b in atom.bonds:
                other = b.atom2 if b.atom1 is atom else b.atom1
                if other.residue is residue and other.atomic_number == 1:
                    n_bonded_h.add(other.idx)
    half_rmin_scale = 10.0 * (2.0 ** (1.0 / 6.0)) * 0.5
    for atom in residue.atoms:
        ta = ft.atoms[ft.getAtomIndexByName(atom.name)]
        nb_p = nb_gen.params.paramsForType[ta.type]
        atom.charge = float(ta.parameters.get('charge', nb_p.get('charge', atom.charge)))
        sigma_nm = float(nb_p['sigma'])
        eps_kj = float(nb_p['epsilon'])
        rmin_half = sigma_nm * half_rmin_scale
        eps_kcal = eps_kj / 4.184
        atype = pmd.AtomType(
            name=str(atom.type or ta.type),
            number=None,
            mass=float(atom.mass),
            atomic_number=int(atom.atomic_number),
        )
        atype.set_lj_params(eps=eps_kcal, rmin=rmin_half)
        atom.atom_type = atype
        atom.solvent_radius = 1.3 if atom.idx in n_bonded_h else _MBONDI2_RADII.get(atom.atomic_number, 1.5)
    for attr in ('_supercharge_system', '_supercharge_atom_types', '_supercharge_assignment'):
        if hasattr(replaced, attr):
            delattr(replaced, attr)
    return replaced


def _target_library_dir(config: WorkflowConfig, candidate) -> Path:
    target_name = candidate.target_spec['name']
    if any(item['name'] == target_name for item in catalog.mixed_templates()):
        mixed_dir = config.resolved_mixed_parameters()
        if mixed_dir is None:
            raise WorkflowError(f'Mixed bivalent template {target_name} requires parameters/mixed/')
        return mixed_dir
    return Path(config.parameters_dir)


def _mutate(structure, info, candidate, library, config: WorkflowConfig, reference, directory=None, *, relax=True, fast_plan=False):
    import parmed
    mode = config.resolved_mode()
    companion = config.resolved_companion_parameters()
    mixed_dir = config.resolved_mixed_parameters()
    target_name = candidate.target_spec['name']
    is_mixed_target = any(item['name'] == target_name for item in catalog.mixed_templates())
    for residue in info.residues:
        if residue.source_mode is not None and residue.source_mode != mode and residue.canonical_name == target_name:
            raise WorkflowError(
                f'Selected site {candidate.candidate_id} produces residue name {target_name} ({mode}), '
                f'which collides with existing {residue.source_mode} residue {target_name} at ordinal {residue.ordinal} '
                '(N-terminal anionized and C-terminal cationized ASZ/GLZ share one 3-letter PDB/OFF name)'
            )
    templates = parmed.amber.AmberOFFLibrary.parse(str(library))
    template = templates[target_name]
    state = info.residues[candidate.residue_ordinal - 1]
    mapping = inherited_atom_map(structure, state, template, candidate.target_spec, mode=mode)
    replaced = builder.replace_residue(structure, state.ordinal - 1, template, mapping)
    typed = (
        _assign_plan_residue_params(replaced, state.ordinal - 1, config.parameters_dir, config.force_field, mode=mode)
        if ((fast_plan or relax) and not is_mixed_target) else None
    )
    if typed is None:
        typed, _ = parameter_assignment.parameterize(
            replaced, config.parameters_dir, force_field=config.force_field,
            mode=mode, extra_folder=companion, mixed_folder=mixed_dir,
        )
    current = _inspect(typed, config)
    placement = _geometry(current)
    axes = _rotatable_bonds(typed, current, state.ordinal)
    steric = dict(rotations_degrees=[], reason='No permitted nonamide heavy-atom rotation')
    if axes:
        typed.coordinates, steric = choose_rotamer(
            current.coordinates, current.bonds, current.lj_radii_A, axes,
            residue_ids=[str(atom.residue_ordinal) for atom in current.atoms],
            protected_atoms=current.protected_atoms, disulfide_bonds=current.disulfide_bonds,
            beam_width=config.beam_width)
        current = replace(current, coordinates=np.asarray(typed.coordinates, dtype=float))
    if relax:
        minimized, minimization = _minimize(
            typed, config, _reference_positions(current, reference), directory,
            restraint_indices=_restraint_indices(current, config.restraint_atoms, reference=reference),
        )
        final, system = _vacuum_system(
            minimized, config.parameters_dir, config.force_field,
            mode=mode, extra_folder=companion, mixed_folder=mixed_dir,
        )
        final_info = _inspect(final, config)
    elif fast_plan and getattr(typed, '_supercharge_system', None) is None:
        final, system, minimization = typed, None, None
        final_info = current
    else:
        final, system = _vacuum_system(
            typed, config.parameters_dir, config.force_field,
            mode=mode, extra_folder=companion, mixed_folder=mixed_dir,
        )
        minimization = None
        final_info = _inspect(final, config)
    if (len(final_info.residues) != len(info.residues)
            or _active_modified_count(final_info, mode) != _active_modified_count(info, mode) + 1
            or _other_modified_count(final_info, mode) != _other_modified_count(info, mode)):
        raise WorkflowError('Mutation did not add exactly one independent chemical group')
    old_ss = {tuple(sorted((info.atoms[i].residue_ordinal, info.atoms[j].residue_ordinal))) for i, j in info.disulfide_bonds}
    new_ss = {tuple(sorted((final_info.atoms[i].residue_ordinal, final_info.atoms[j].residue_ordinal))) for i, j in final_info.disulfide_bonds}
    if old_ss != new_ss:
        raise WorkflowError('Mutation changed the native disulfide set')
    for before, after in zip(info.residues, final_info.residues):
        roles = ('N', 'C', 'CB')
        if all(name in before.native_atom_indices and name in after.native_atom_indices for name in (*roles, 'CA')):
            first = np.array([info.coordinates[before.native_atom_indices[name]] - info.coordinates[before.native_atom_indices['CA']] for name in roles])
            second = np.array([final_info.coordinates[after.native_atom_indices[name]] - final_info.coordinates[after.native_atom_indices['CA']] for name in roles])
            if np.linalg.det(first) * np.linalg.det(second) <= 0 or abs(np.linalg.det(second)) < 0.1:
                raise WorkflowError(f'Mutation inverted or flattened alpha stereochemistry at residue {before.ordinal}')
    return final, system, dict(atom_map=mapping, placement_geometry=placement,
                               final_geometry=_geometry(final_info), sterics=steric, minimization=minimization)


def _carboxyl_groups(info):
    neighbours = {}
    for i, j in info.bonds:
        neighbours.setdefault(i, set()).add(j)
        neighbours.setdefault(j, set()).add(i)
    groups = {}
    for candidate in info.candidates:
        first, second = candidate.oxygen_indices
        carbon = neighbours.get(first, set()) & neighbours.get(second, set())
        if len(carbon) != 1:
            raise WorkflowError(f'Carboxyl group {candidate.candidate_id} has no unique carbon')
        groups[candidate.candidate_id] = (next(iter(carbon)), first, second)
    return groups


def _site_frames(info):
    return {candidate.candidate_id: candidate.frame_indices for candidate in info.candidates}


def _rank_sites(structure, info, step, total_groups, attempt, config: WorkflowConfig):
    mode = config.resolved_mode()
    spec = mode_spec(mode)
    probe_radius = config.resolved_probe_radius()
    sampling = dict(spacing_A=config.sampling_spacing_A, sphere_radius_A=config.sphere_radius_A, mode=mode)
    if mode == 'cationize':
        LOG.info('Step %d/%d: evaluating %s potential for %d remaining carboxyl groups',
                 step, total_groups, config.solver.upper(), len(info.candidates))
        groups = _carboxyl_groups(info)
    else:
        LOG.info('Step %d/%d: measuring the accessibility of %d remaining amines',
                 step, total_groups, len(info.candidates))
        groups = _site_frames(info)
    samples = site_selection.sample_sites(info.coordinates, info.lj_radii_A, groups, probe_radius, **sampling)
    has_points = lambda found: any(len(index) for index in found.indices.values())
    buried_fallback = False
    if groups and not has_points(samples):
        buried_fallback = True
        LOG.warning(
            'Step %d/%d: no remaining %s is accessible at probe radius %.4g A (%s); '
            'proceeding with buried-site fallback',
            step, total_groups, spec.group_noun, probe_radius, ', '.join(sorted(groups)),
        )
        samples = site_selection.sample_sites(info.coordinates, info.lj_radii_A, groups, 0.0, **sampling)
        if not has_points(samples):
            samples = site_selection.sample_sites(info.coordinates, np.full(len(info.lj_radii_A), 0.25),
                                                  groups, 0.0, **sampling)
    pb = None
    if mode == 'cationize':
        scores, pb = solve(
            structure, info, samples, attempt / 'pb', config.resolved_apbs(), solver=config.solver,
            provenance=dict(step=step, total_carboxyl_groups=total_groups), keep_map=config.keep_maps,
            pbsa_nonlinear=config.pbsa_nonlinear,
        )
        rows, unavailable = site_selection.rank_potential_sites(scores, samples, spacing_A=config.sampling_spacing_A)
    else:
        rows, unavailable = site_selection.rank_accessible_sites(samples, spacing_A=config.sampling_spacing_A)
    ranking, tied = site_selection.order_sites(rows, info.candidates)
    if unavailable and not buried_fallback:
        LOG.warning(
            'Step %d/%d: %d buried %s(s) not accessible at probe radius %.4g A (%s); '
            'ranking accessible sites first',
            step, total_groups, len(unavailable), spec.group_noun, probe_radius, ', '.join(unavailable),
        )
    record = dict(rule=site_selection.SITE_RULES[mode], rows=[asdict(row) for row in ranking], unavailable=unavailable)
    if buried_fallback:
        record['buried_fallback'] = True
    if len(tied) > 1:
        record['tied_at_top'] = tied
        LOG.warning('Step %d/%d: %d sites have the same score (symmetry copies); residue order selects %s from %s',
                    step, total_groups, len(tied), tied[0], ', '.join(tied))
    return ranking, tied, record, pb


def _selection_record(info, step, candidate, ranking, tied, *, replayed, mode='cationize'):
    row = next((item for item in ranking if item.candidate_id == candidate.candidate_id), None)
    others = [item.score for item in ranking if item is not row]
    state = info.residues[candidate.residue_ordinal - 1]
    gap = max(0.0, min(others) - row.score) if row and others else None
    score_val = row.score if row else None
    rec = dict(
        step=step, candidate_id=candidate.candidate_id, chain=state.chain_id,
        residue=state.original_id or '', residue_name=state.input_name, group=candidate.group,
        score=score_val, gap_to_next=gap,
        tied_sites=len(tied) if ranking else None, replayed=replayed,
        rule_choice=ranking[0].candidate_id if ranking else None,
    )
    if mode == 'cationize':
        rec['score_kBT'] = score_val
        rec['gap_to_next_kBT'] = gap
    return row, rec


def _rank_from_cache(site_cache, info, config: WorkflowConfig, step, total_groups):
    mode = config.resolved_mode()
    spec = mode_spec(mode)
    probe_radius = config.resolved_probe_radius()
    if mode == 'cationize':
        pieces, weights, phi_parts, indices, offset = [], [], [], {}, 0
        for cid in _carboxyl_groups(info):
            entry = site_cache[cid]
            pts, w, phi = entry['points'], entry['weights'], entry['phi']
            indices[cid] = np.arange(offset, offset + len(pts))
            if len(pts):
                pieces.append(pts)
                weights.append(w)
                phi_parts.append(phi)
                offset += len(pts)
        if not pieces:
            return [], sorted(info.candidates, key=lambda c: c.candidate_id), {}
        points = np.concatenate(pieces, axis=0)
        samples = site_selection.SiteSamples(
            points, indices, np.zeros(len(points), dtype=bool), np.concatenate(weights)
        )
        scores = np.concatenate(phi_parts)
        rows, unavailable = site_selection.rank_potential_sites(scores, samples, spacing_A=config.sampling_spacing_A)
    else:
        rows, unavailable = [], []
        for candidate in info.candidates:
            row = site_cache[candidate.candidate_id]['row']
            if row is None:
                unavailable.append(candidate.candidate_id)
            else:
                rows.append(row)
        unavailable.sort()
    ranking, tied = site_selection.order_sites(rows, info.candidates)
    if unavailable:
        LOG.warning(
            'Step %d/%d: %d buried %s(s) not accessible at probe radius %.4g A (%s); '
            'ranking accessible sites first',
            step, total_groups, len(unavailable), spec.group_noun, probe_radius, ', '.join(unavailable),
        )
    record = dict(rule=site_selection.SITE_RULES[mode], rows=[asdict(row) for row in ranking], unavailable=unavailable)
    if len(tied) > 1:
        record['tied_at_top'] = tied
        LOG.warning('Step %d/%d: %d sites have the same score (symmetry copies); residue order selects %s from %s',
                    step, total_groups, len(tied), tied[0], ', '.join(tied))
    return ranking, tied, record


def _plan_site_order(config: WorkflowConfig, structure, reference, total_groups, count, directory):
    mode = config.resolved_mode()
    spec = mode_spec(mode)
    probe_radius = config.resolved_probe_radius()
    apbs_cfg = config.resolved_apbs()
    directory = Path(directory)
    if directory.exists():
        failed = _attempt_directory(directory.parent / 'partial_plans', 0)
        directory.rename(failed / 'plan')
    selections = []
    use_incremental = (count > 1) if mode == 'anionize' else (config.solver == 'coulomb' and count > 1)
    fast_plan = True if mode == 'anionize' else (config.solver != 'pbsa')
    sampling = dict(spacing_A=config.sampling_spacing_A, sphere_radius_A=config.sphere_radius_A, mode=mode)
    amine_extent = config.sphere_radius_A + site_selection.WINDOW_A + 0.05
    site_cache = None
    prev_mut = None
    for step in range(1, count + 1):
        info = _inspect(structure, config)
        attempt = directory / f'{step:06d}'
        attempt.mkdir(parents=True)
        cand_by_id = {c.candidate_id: c for c in info.candidates}
        groups = _carboxyl_groups(info) if mode == 'cationize' else _site_frames(info)
        if not use_incremental or site_cache is None or prev_mut is None:
            if not use_incremental:
                ranking, tied, record, _ = _rank_sites(structure, info, step, total_groups, attempt, config)
            else:
                if mode == 'cationize':
                    LOG.info('Step %d/%d: evaluating COULOMB potential for %d remaining carboxyl groups',
                             step, total_groups, len(info.candidates))
                else:
                    LOG.info('Step %d/%d: measuring the accessibility of %d remaining amines',
                             step, total_groups, len(info.candidates))
                samples = site_selection.sample_sites(info.coordinates, info.lj_radii_A, groups, probe_radius, **sampling)
                if groups and not any(len(idx) for idx in samples.indices.values()):
                    ranking, tied, record, _ = _rank_sites(structure, info, step, total_groups, attempt, config)
                    site_cache = None
                elif mode == 'cationize':
                    scores, _ = solve(
                        structure, info, samples, attempt / 'pb', apbs_cfg, solver='coulomb',
                        provenance=dict(step=step, total_carboxyl_groups=total_groups), keep_map=config.keep_maps,
                    )
                    site_cache = {}
                    for cid, (_, o1, o2) in groups.items():
                        idx = samples.indices[cid]
                        pts = samples.points[idx]
                        mid = (info.coordinates[o1] + info.coordinates[o2]) * 0.5
                        half_oo = max(
                            float(np.linalg.norm(info.coordinates[o1] - mid)),
                            float(np.linalg.norm(info.coordinates[o2] - mid)),
                        )
                        extent = config.sphere_radius_A + site_selection.WINDOW_A + half_oo + 0.05
                        site_cache[cid] = dict(mid=mid, extent=extent, points=pts, weights=samples.weights[idx], phi=scores[idx])
                    ranking, tied, record = _rank_from_cache(site_cache, info, config, step, total_groups)
                else:
                    rows, _ = site_selection.rank_accessible_sites(samples, spacing_A=config.sampling_spacing_A)
                    row_by_id = {r.candidate_id: r for r in rows}
                    site_cache = {cid: dict(center=info.coordinates[tri[1]].copy(), row=row_by_id.get(cid))
                                  for cid, tri in groups.items()}
                    ranking, tied, record = _rank_from_cache(site_cache, info, config, step, total_groups)
        else:
            if mode == 'cationize':
                LOG.info('Step %d/%d: incrementally updating COULOMB potential for %d remaining carboxyl groups',
                         step, total_groups, len(info.candidates))
                prev_cid, prev_ord, old_res_xyz, old_res_q, old_max_lj = prev_mut
            else:
                LOG.info('Step %d/%d: incrementally updating accessibility for %d remaining amines',
                         step, total_groups, len(info.candidates))
                prev_cid, prev_ord, old_res_xyz, old_max_lj = prev_mut
            site_cache.pop(prev_cid, None)
            new_indices = list(info.residues[prev_ord - 1].atom_indices)
            new_res_xyz = info.coordinates[new_indices]
            new_max_lj = float(np.max(info.lj_radii_A[new_indices]))
            mut_pts = np.vstack([old_res_xyz, new_res_xyz])
            mut_center = np.mean(mut_pts, axis=0)
            mut_radius = float(np.max(np.linalg.norm(mut_pts - mut_center, axis=1)))
            reach_mut = mut_radius + max(old_max_lj, new_max_lj) + probe_radius + site_selection.WINDOW_A
            if mode == 'cationize':
                new_res_q = info.charges_e[new_indices]
                affected_groups, unaffected_cids = {}, []
                for cid, tri in groups.items():
                    entry = site_cache.get(cid)
                    if (entry is None
                            or cand_by_id[cid].residue_ordinal == prev_ord
                            or float(np.linalg.norm(entry['mid'] - mut_center)) <= reach_mut + entry['extent']):
                        affected_groups[cid] = tri
                    else:
                        unaffected_cids.append(cid)
                if affected_groups:
                    aff_samples = site_selection.sample_sites(info.coordinates, info.lj_radii_A, affected_groups, probe_radius, **sampling)
                    aff_scores = np.zeros(len(aff_samples.points))
                    if len(aff_samples.points):
                        aff_scores[~aff_samples.blocked] = screened_coulomb(
                            info.coordinates, info.charges_e, aff_samples.points[~aff_samples.blocked],
                            temperature_K=apbs_cfg.temperature_K,
                            dielectric=apbs_cfg.solvent_dielectric,
                            salt_M=apbs_cfg.salt_M,
                        )
                    for cid, (_, o1, o2) in affected_groups.items():
                        idx = aff_samples.indices[cid]
                        pts = aff_samples.points[idx]
                        mid = (info.coordinates[o1] + info.coordinates[o2]) * 0.5
                        half_oo = max(
                            float(np.linalg.norm(info.coordinates[o1] - mid)),
                            float(np.linalg.norm(info.coordinates[o2] - mid)),
                        )
                        extent = config.sphere_radius_A + site_selection.WINDOW_A + half_oo + 0.05
                        site_cache[cid] = dict(mid=mid, extent=extent, points=pts, weights=aff_samples.weights[idx], phi=aff_scores[idx])
                slices, pts_chunks, offset = [], [], 0
                for cid in unaffected_cids:
                    pts = site_cache[cid]['points']
                    if len(pts):
                        slices.append((cid, offset, offset + len(pts)))
                        pts_chunks.append(pts)
                        offset += len(pts)
                if pts_chunks:
                    all_pts = np.concatenate(pts_chunks, axis=0)
                    delta = (
                        screened_coulomb(new_res_xyz, new_res_q, all_pts, temperature_K=apbs_cfg.temperature_K,
                                         dielectric=apbs_cfg.solvent_dielectric, salt_M=apbs_cfg.salt_M)
                        - screened_coulomb(old_res_xyz, old_res_q, all_pts, temperature_K=apbs_cfg.temperature_K,
                                           dielectric=apbs_cfg.solvent_dielectric, salt_M=apbs_cfg.salt_M)
                    )
                    for cid, a, b in slices:
                        site_cache[cid]['phi'] = site_cache[cid]['phi'] + delta[a:b]
                if groups and not any(len(site_cache[cid]['points']) for cid in groups):
                    ranking, tied, record, _ = _rank_sites(structure, info, step, total_groups, attempt, config)
                    site_cache = None
                else:
                    ranking, tied, record = _rank_from_cache(site_cache, info, config, step, total_groups)
            else:
                affected_groups = {
                    cid: tri for cid, tri in groups.items()
                    if (cid not in site_cache
                        or cand_by_id[cid].residue_ordinal == prev_ord
                        or float(np.linalg.norm(site_cache[cid]['center'] - mut_center)) <= reach_mut + amine_extent)
                }
                if affected_groups:
                    aff_samples = site_selection.sample_sites(info.coordinates, info.lj_radii_A, affected_groups, probe_radius, **sampling)
                    aff_rows, _ = site_selection.rank_accessible_sites(aff_samples, spacing_A=config.sampling_spacing_A)
                    aff_by_id = {r.candidate_id: r for r in aff_rows}
                    for cid, tri in affected_groups.items():
                        site_cache[cid] = dict(center=info.coordinates[tri[1]].copy(), row=aff_by_id.get(cid))
                if groups and not any(site_cache[cid]['row'] is not None for cid in groups):
                    ranking, tied, record, _ = _rank_sites(structure, info, step, total_groups, attempt, config)
                    site_cache = None
                else:
                    ranking, tied, record = _rank_from_cache(site_cache, info, config, step, total_groups)
        if not ranking:
            raise WorkflowError(f'No accessible unmodified {spec.group_noun} remains')
        _json(attempt / 'ranking.json', record, compact=True)
        candidate = cand_by_id[ranking[0].candidate_id]
        _, selection = _selection_record(info, step, candidate, ranking, tied, replayed=False, mode=mode)
        selections.append(selection)
        unit_suffix = ' kBT' if mode == 'cationize' else ''
        LOG.info('Plan step %d: %s (score %.6g%s)', step, candidate.candidate_id, ranking[0].score, unit_suffix)
        if use_incremental:
            res_idx = list(info.residues[candidate.residue_ordinal - 1].atom_indices)
            if mode == 'cationize':
                prev_mut = (candidate.candidate_id, candidate.residue_ordinal, info.coordinates[res_idx].copy(),
                            info.charges_e[res_idx].copy(), float(np.max(info.lj_radii_A[res_idx])))
            else:
                prev_mut = (candidate.candidate_id, candidate.residue_ordinal, info.coordinates[res_idx].copy(),
                            float(np.max(info.lj_radii_A[res_idx])))
        structure, _, _ = _mutate(
            structure, info, candidate, require_validated_template(_target_library_dir(config, candidate), candidate),
            config, reference, relax=False, fast_plan=fast_plan,
        )
    return selections


def _one_step(structure, info, step, total_groups, steps_root, config: WorkflowConfig, reference,
              previous_protonation=None, export=True, forced_site=None, planned=None):
    mode = config.resolved_mode()
    spec = mode_spec(mode)
    attempt = _attempt_directory(steps_root, step)
    by_id = {candidate.candidate_id: candidate for candidate in info.candidates}
    target = forced_site or (planned or {}).get('candidate_id')
    pb = None
    if target is None:
        ranking, tied, ranking_record, pb = _rank_sites(structure, info, step, total_groups, attempt, config)
        if not ranking:
            raise WorkflowError(f'No accessible unmodified {spec.group_noun} remains')
        candidate = by_id[ranking[0].candidate_id]
        row, selection = _selection_record(info, step, candidate, ranking, tied, replayed=False, mode=mode)
    else:
        if target not in by_id:
            raise WorkflowError(f'Site order step {step}: {target} is not an unmodified {spec.group_noun} of the current structure')
        candidate, row = by_id[target], None
        ranking_record = dict(rule=site_selection.SITE_RULES[mode], rows=[], unavailable=[],
                              followed=dict(site=target, source='site order file' if forced_site else 'plan'))
        selection = planned if forced_site is None else _selection_record(info, step, candidate, [], [], replayed=True, mode=mode)[1]
    _json(attempt / 'ranking.json', ranking_record, compact=True)
    library = require_validated_template(_target_library_dir(config, candidate), candidate)
    score_val = selection.get('score', selection.get('score_kBT'))
    unit_suffix = ' kBT' if mode == 'cationize' else ''
    LOG.info('Step %d: %s -> %s (score %s%s)', step, candidate.candidate_id,
             candidate.target_spec['name'], 'n/a' if score_val is None else format(score_val, '.6g'), unit_suffix)
    final, system, mutation = _mutate(structure, info, candidate, library, config, reference, attempt / 'minimum')
    final, protonation = _protonate(final, attempt / 'protonation', config, reference, previous_protonation)
    companion = config.resolved_companion_parameters()
    mixed_dir = config.resolved_mixed_parameters()
    final, system = _vacuum_system(
        final, config.parameters_dir, config.force_field,
        mode=mode, extra_folder=companion, mixed_folder=mixed_dir,
    )
    updated = _inspect(final, config)
    modified = _active_modified_count(updated, mode)
    if modified + len(updated.candidates) != total_groups:
        raise WorkflowError('Total independently targetable group count changed')
    checkpoint = attempt / 'checkpoint'
    meta = dict(
        mode=mode, step=step, modified_groups=modified, selected=asdict(candidate),
        score=asdict(row) if row else None, selection=selection, library_path=str(library.resolve()),
        library_sha256=_sha(library), mutation=mutation,
        ranking_sha256=_sha(attempt / 'ranking.json'),
        protein_charge_e=float(updated.charges_e.sum()),
        protonation=_checkpoint_protonation(protonation),
        parameters_dir=str(Path(config.parameters_dir).resolve()), force_field=config.force_field,
    )
    if companion is not None and _other_modified_count(updated, mode) > 0:
        meta['companion_parameters_dir'] = str(companion)
    if mixed_dir is not None and any(r.source_mode == 'mixed' for r in updated.residues):
        meta['mixed_parameters_dir'] = str(mixed_dir)
    if mode == 'cationize':
        meta['PB'] = pb
        meta['field_artifacts'] = (
            {path.name: _sha(path) for path in (attempt / 'pb').iterdir() if path.is_file()}
            if (attempt / 'pb').is_dir() else {}
        )
    marker = _save_checkpoint(
        final, system, checkpoint, meta,
        formats=config.formats if export else None, force_field=config.force_field,
        audit_directory=attempt / 'protonation', mode=mode,
    )
    return final, system, checkpoint, marker


def _warn_if_not_reproducible(config: WorkflowConfig, replay):
    mode = config.resolved_mode()
    spec = mode_spec(mode)
    reproducible = config.engine != 'openmm' or config.platform == 'Reference' or (
        config.platform == 'CPU' and config.threads == 1)
    if config.relaxed_ranking and replay is None and not reproducible:
        LOG.warning('Sites are ranked on minimized structures, and OpenMM minimization on %s with %s is not '
                    'bit-for-bit repeatable. A repeated launch can choose another %s order. Use CPU '
                    'with one thread, or replay a saved SITE_ORDER.csv with --site-order.',
                    config.platform, f'{config.threads} threads' if config.platform == 'CPU' else 'this device',
                    spec.group_noun)


def run(config: WorkflowConfig):
    """Create or automatically resume one hash-verified progressive run."""
    from .catalog import use_parameter_libraries
    mode = config.resolved_mode()
    with use_parameter_libraries(**{mode: config.parameters_dir}):
        return _run_single_impl(config)


def _run_single_impl(config: WorkflowConfig):
    mode = config.resolved_mode()
    spec = mode_spec(mode)
    total_key = 'total_carboxyl_groups' if mode == 'cationize' else 'total_amine_groups'
    signature = validate_inputs(config)
    raw_replay = site_selection.read_site_order(config.site_order_path) if config.site_order_path is not None else None
    replay = None
    _warn_if_not_reproducible(config, raw_replay)
    pdb_report = None
    if config.pdb_path is not None:
        from .preflight import check_pdb
        pdb_report = check_pdb(config.pdb_path)
        if not pdb_report['ok']:
            raise WorkflowError('PDB check failed: ' + '; '.join(i['message'] for i in pdb_report['issues'] if i['severity'] == 'error'))
    root = Path(config.output_dir).resolve()
    new = not root.exists()
    if new:
        structure, system = _initial_structure(config, pdb_report=pdb_report)
        initial = _inspect(structure, config)
        if raw_replay is not None:
            try:
                replay = site_selection.resolve_site_order(raw_replay, initial, mode=mode)
            except ValueError as exc:
                raise WorkflowError(str(exc)) from exc
        modified = _active_modified_count(initial, mode)
        total = modified + len(initial.candidates)
        plan = stage_counts(total, config.percentages)
        if any(label != '0' and count < modified for label, count in plan):
            raise WorkflowError('A requested percentage is below the already modified input group count')
        zero_rounded = [label for label, count in plan if label != '0' and count == 0]
        if zero_rounded:
            LOG.warning('Requested percentage(s) %s round to 0 modified groups out of %d %s sites',
                        ', '.join(f'{label}%' for label in zero_rounded), total, spec.group_noun)
        reference = _native_reference(initial, config.restraint_atoms)
        root.mkdir(parents=True)
        try:
            _json(root / 'RUN.json', signature)
        except BaseException:
            try:
                root.rmdir()
            except OSError:
                pass
            raise
    with (root / '.run.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise WorkflowError('This output directory already has an active workflow') from exc
        internal = root / 'internal'
        baseline = internal / 'baseline'

        def site_plan():
            if config.relaxed_ranking or raw_replay is not None:
                return None
            return _plan_site_order(config, structure, reference, total, max(count for _, count in plan) - modified,
                                    internal / 'plan')

        if new:
            _json(root / 'REFERENCE.json', dict(mode=mode, positions=reference, total_groups=total,
                                                initial_modified_groups=modified, stages=plan,
                                                site_plan=site_plan()), compact=True)
        from .residue_library import export_residue_library
        export_residue_library(config.parameters_dir, root / 'residue_templates', mode=mode)
        if not (baseline / 'STEP_COMPLETE.json').is_file():
            if not new:
                structure, system = _initial_structure(config, pdb_report=pdb_report)
                initial = _inspect(structure, config)
                modified = _active_modified_count(initial, mode)
                total = modified + len(initial.candidates)
                plan = stage_counts(total, config.percentages)
                reference = _native_reference(initial, config.restraint_atoms)
                expected = dict(mode=mode, positions=reference, total_groups=total, initial_modified_groups=modified, stages=plan)
                if (root / 'REFERENCE.json').exists():
                    stored = {key: value for key, value in json.loads((root / 'REFERENCE.json').read_text()).items() if key != 'site_plan'}
                    if stored != json.loads(json.dumps(expected)):
                        raise WorkflowError('Incomplete baseline source reference changed')
                else:
                    _json(root / 'REFERENCE.json', dict(expected, site_plan=site_plan()), compact=True)
            if baseline.exists():
                if baseline.is_symlink() or not baseline.is_dir():
                    raise WorkflowError('Unsafe incomplete baseline')
                failed = _attempt_directory(internal / 'partial_baselines', 0)
                baseline.rename(failed / 'checkpoint')
            attempt = _attempt_directory(internal / 'baseline_attempts', 0)
            baseline_audit = attempt / 'protonation'
            LOG.info('Preparing baseline: %s restrained minimization with %s', config.engine, config.force_field)
            companion = config.resolved_companion_parameters()
            mixed_dir = config.resolved_mixed_parameters()
            structure, baseline_minimum = _minimize(
                structure, config, _reference_positions(initial, reference), attempt / 'minimum',
                reference=reference,
            )
            structure, protonation = _protonate(structure, baseline_audit, config, reference)
            structure, system = _vacuum_system(
                structure, config.parameters_dir, config.force_field,
                mode=mode, extra_folder=companion, mixed_folder=mixed_dir,
            )
            initial = _inspect(structure, config)
            used_map = _used_templates(initial, config.parameters_dir, mode=mode, companion_dir=companion, mixed_dir=mixed_dir)
            template_hashes = {
                (name if owner_mode == mode else f'{owner_mode}:{name}'): _sha(lib_path)
                for (owner_mode, name), lib_path in used_map.items()
            }
            baseline_meta = dict(
                mode=mode, step=0, modified_groups=modified,
                reference_sha256=_sha(root / 'REFERENCE.json'),
                template_hashes=template_hashes,
                protein_charge_e=float(initial.charges_e.sum()),
                protonation=_checkpoint_protonation(protonation),
                baseline_minimization=baseline_minimum, force_field=config.force_field,
                parameters_dir=str(Path(config.parameters_dir).resolve()),
            )
            if companion is not None and _other_modified_count(initial, mode) > 0:
                baseline_meta['companion_parameters_dir'] = str(companion)
            if mixed_dir is not None and any(r.source_mode == 'mixed' for r in initial.residues):
                baseline_meta['mixed_parameters_dir'] = str(mixed_dir)
            _save_checkpoint(
                structure, system, baseline, baseline_meta,
                formats=config.formats, force_field=config.force_field,
                audit_directory=baseline_audit, preflight=pdb_report, mode=mode,
            )
        if not (baseline / 'STEP_COMPLETE.json').is_file():
            raise WorkflowError('Baseline is incomplete; preserved files require a new output directory')
        baseline_record = json.loads((baseline / 'STEP_COMPLETE.json').read_text())
        if _sha(root / 'REFERENCE.json') != baseline_record['reference_sha256']:
            raise WorkflowError('Native reference positions or percentage plan changed')
        reference_record = json.loads((root / 'REFERENCE.json').read_text())
        reference, total = reference_record['positions'], reference_record['total_groups']
        plan = [(label, int(count)) for label, count in reference_record['stages']]
        checkpoints = [baseline]
        steps_root = internal / 'steps'
        steps_root.mkdir(exist_ok=True)
        checkpoints.extend(path.parent for path in sorted(steps_root.glob('*/checkpoint/STEP_COMPLETE.json')))
        committed = {}
        for checkpoint in checkpoints:
            record = json.loads((checkpoint / 'STEP_COMPLETE.json').read_text())
            verify_artifacts(checkpoint, record['artifacts'])
            step = record['step']
            if step in committed:
                raise WorkflowError('Duplicate committed step; output history is ambiguous')
            for key_name, digest in record.get('template_hashes', {}).items():
                if ':' in key_name:
                    owner_mode, name = key_name.split(':', 1)
                    if owner_mode == mode:
                        lib_dir = Path(config.parameters_dir)
                    elif owner_mode == 'mixed':
                        lib_dir = config.resolved_mixed_parameters()
                    else:
                        lib_dir = config.resolved_companion_parameters()
                    if lib_dir is None or _sha(lib_dir / (name + '.lib')) != digest:
                        raise WorkflowError('A baseline companion residue library changed')
                else:
                    if _sha(Path(config.parameters_dir) / (key_name + '.lib')) != digest:
                        raise WorkflowError('A baseline residue library changed')
            if step:
                if mode == 'cationize' and 'field_artifacts' in record:
                    verify_artifacts(checkpoint.parent / 'pb', record['field_artifacts'])
                if _sha(checkpoint.parent / 'ranking.json') != record['ranking_sha256']:
                    raise WorkflowError('Committed ranking changed')
                library = Path(record['library_path'])
                if not library.is_file() or _sha(library) != record['library_sha256']:
                    raise WorkflowError('A previously used residue library changed')
            committed[step] = (checkpoint, record)
        if sorted(committed) != list(range(max(committed) + 1)):
            raise WorkflowError('Committed step history has a gap')
        if raw_replay is not None and replay is None:
            baseline_structure, _, _ = _read_checkpoint(baseline, mode=mode)
            try:
                replay = site_selection.resolve_site_order(raw_replay, _inspect(baseline_structure, config), mode=mode)
            except ValueError as exc:
                raise WorkflowError(str(exc)) from exc
        planned = reference_record.get('site_plan') or []
        if replay is None and not config.relaxed_ranking and reference_record.get('site_plan') is None:
            raise WorkflowError('The run record has no site plan')
        for number, (_, record) in committed.items():
            if number and replay is not None and number <= len(replay) and record['selection']['candidate_id'] != replay[number - 1]:
                raise WorkflowError(f'Committed step {number} differs from the site order file')
            if number and number <= len(planned) and record['selection']['candidate_id'] != planned[number - 1]['candidate_id']:
                raise WorkflowError(f'Committed step {number} differs from the site plan')
        initial_count = reference_record['initial_modified_groups']
        maximum = max(count for _, count in plan)
        step = max(committed)
        latest, latest_record = committed[step]
        structure, system, _ = _read_checkpoint(latest, mode=mode)
        _used_templates(
            _inspect(structure, config), config.parameters_dir,
            mode=mode, companion_dir=config.resolved_companion_parameters(),
            mixed_dir=config.resolved_mixed_parameters(),
        )
        for label, target in plan:
            target_step = 0 if label == '0' else target - initial_count
            if target_step in committed:
                checkpoint, record = committed[target_step]
                _export_stage(root, label, checkpoint, dict(
                    mode=mode, requested_percent=label, modified_groups=record['modified_groups'],
                    **{total_key: total}, step=target_step,
                ))
        if replay is not None and len(replay) < maximum - initial_count:
            LOG.warning('The site order file lists %d steps; later steps follow the ranking rule', len(replay))
        stage_steps = {target - initial_count for label, target in plan if label != '0'}
        while initial_count + step < maximum:
            info = _inspect(structure, config)
            structure, system, latest, latest_record = _one_step(
                structure, info, step + 1, total, steps_root, config, reference,
                previous_protonation=latest_record.get('protonation', {}).get('history', {}),
                export=config.export_every_step or step + 1 in stage_steps,
                forced_site=replay[step] if replay is not None and step < len(replay) else None,
                planned=planned[step] if step < len(planned) else None,
            )
            step += 1
            committed[step] = (latest, latest_record)
            _write_site_order(root, committed, mode=mode)
            for label, target in plan:
                if label != '0' and target == initial_count + step:
                    _export_stage(root, label, latest, dict(
                        mode=mode, requested_percent=label, modified_groups=target,
                        **{total_key: total}, step=step,
                    ))
        for label, target in plan:
            target_step = 0 if label == '0' else target - initial_count
            checkpoint, record = committed[target_step]
            _export_stage(root, label, checkpoint, dict(
                mode=mode, requested_percent=label, modified_groups=record['modified_groups'],
                **{total_key: total}, step=target_step,
            ))
        if step:
            _write_site_order(root, committed, mode=mode)
        completed = dict(
            mode=mode, total_groups=total, **{total_key: total},
            final_modified_groups=initial_count + step,
            stages=[label for label, _ in plan], last_checkpoint=str(latest.relative_to(root)),
        )
        if not (root / 'RUN_COMPLETE.json').exists():
            _json(root / 'RUN_COMPLETE.json', completed)
        return completed


_MIX_SCIENTIFIC_NOTE = (
    'Mixed-mode scientific caveats: '
    '(1) Non-orthogonality in wet-lab one-pot reactions: sequential carboxyl amidation '
    '(EDC/ethylenediamine) and amine succinylation (succinic anhydride) are not mutually '
    'orthogonal without protecting-group or solid-phase masking because introduced amines '
    'and carboxylates would cross-react. In silico, newly introduced arms remain locked '
    'against cross-reaction to produce computational ampholytic / charge-patterned models. '
    '(2) Order dependence: cationization ranks sites by electrostatic potential (Coulomb/APBS/PBSA), '
    'whereas anionization ranks by solvent-accessible volume. Consequently, cationize-first, '
    'anionize-first, and alternate (--start-with cationize vs anionize) can select different '
    'local site sequences, especially on small peptides or adjacent oppositely charged patches.'
)


@dataclass(frozen=True)
class MixConfig:
    output_dir: Path
    cationize_percent: str | float | int
    anionize_percent: str | float | int
    cationize_parameters_dir: Path
    anionize_parameters_dir: Path
    mixed_parameters_dir: Path | None = None
    order: str = 'alternate'
    start_with: str = 'cationize'
    apbs: APBSConfig | None = None
    topology_path: Path | None = None
    coordinates_path: Path | None = None
    pdb_path: Path | None = None
    cationize_probe_radius_A: float | None = None
    anionize_probe_radius_A: float | None = None
    sampling_spacing_A: float = 1.0
    keep_maps: bool = False
    platform: str = 'CPU'
    restraint_kcal_A2: float = 10.0
    restraint_atoms: str = 'backbone'
    tolerance_kcal_A: float = 0.1
    max_iterations: int = 20000
    beam_width: int = 8
    force_field: str = 'ff14SB'
    engine: str = 'openmm'
    engine_executable: str | None = None
    solver: str = 'coulomb'
    pbsa_nonlinear: bool = False
    protonation: str = 'propka'
    pH: float = 7.4
    formats: tuple = ('amber',)
    sphere_radius_A: float = 5.0
    threads: int = 1
    export_every_step: bool = False
    cationize_site_order_path: Path | None = None
    anionize_site_order_path: Path | None = None
    relaxed_ranking: bool = False


def _parse_single_percent(value, name: str) -> str:
    try:
        dec = Decimal(str(value))
    except InvalidOperation as exc:
        raise ValueError(f'{name} must be a finite percentage between 0 and 100') from exc
    if not dec.is_finite() or not 0 <= dec <= 100:
        raise ValueError(f'{name} must be between 0 and 100')
    return format(dec.normalize(), 'f')


def _alternate_schedule(n_cat: int, n_ani: int, *, start_with: str = 'cationize') -> list[str]:
    """Proportional schedule alternating cationize and anionize steps, starting with ``start_with``."""
    first = normalize_mode(start_with)
    schedule, done_cat, done_ani = [], 0, 0
    while done_cat < n_cat or done_ani < n_ani:
        if done_cat == n_cat:
            schedule.append('anionize')
            done_ani += 1
        elif done_ani == n_ani:
            schedule.append('cationize')
            done_cat += 1
        elif done_cat * n_ani < done_ani * n_cat:
            schedule.append('cationize')
            done_cat += 1
        elif done_ani * n_cat < done_cat * n_ani:
            schedule.append('anionize')
            done_ani += 1
        else:
            schedule.append(first)
            if first == 'cationize':
                done_cat += 1
            else:
                done_ani += 1
    return schedule


def _bivalent_summary(info) -> list[dict]:
    return [
        dict(
            residue_ordinal=r.ordinal,
            chain=r.chain_id,
            residue=r.original_id or '',
            residue_name=r.input_name,
            context=r.context,
        )
        for r in info.residues
        if is_bivalent_terminal(r.parent, r.context)
    ]


def _write_mix_site_order(root: Path, committed: dict):
    import csv
    import io

    buf = io.StringIO()
    writer = csv.writer(buf)
    writer.writerow(['step', 'mode', 'candidate_id', 'chain', 'residue', 'residue_name', 'group', 'score', 'replayed'])
    for step in sorted(committed):
        if not step:
            continue
        rec = committed[step][1]
        sel = rec.get('selection', {})
        score = sel.get('score', sel.get('score_kBT'))
        writer.writerow([
            step,
            rec.get('mode', ''),
            sel.get('candidate_id', ''),
            sel.get('chain', ''),
            sel.get('residue', ''),
            sel.get('residue_name', ''),
            sel.get('group', ''),
            '' if score is None else f'{float(score):.6g}',
            bool(sel.get('replayed', False)),
        ])
    path = root / 'SITE_ORDER_MIX.csv'
    if path.is_symlink():
        raise WorkflowError('Unsafe symlink at SITE_ORDER_MIX.csv')
    fd, tmp = _checkpoints._open_unique_temp(root, '.SITE_ORDER_MIX.csv')
    try:
        with os.fdopen(fd, 'w', encoding='utf-8') as fh:
            fh.write(buf.getvalue())
        tmp.replace(path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def _resolve_mix_bivalent_policy(config: MixConfig):
    """Enable mixed bivalent templates (ASM/GLM/LYM) whenever parameters/mixed/ is available."""
    from .resources import mixed_parameters
    mixed_dir = (
        Path(config.mixed_parameters_dir).resolve()
        if config.mixed_parameters_dir is not None
        else mixed_parameters(config.cationize_parameters_dir)
    )
    has_mixed = mixed_dir is not None and (mixed_dir / 'manifest.json').is_file()
    return (mixed_dir if has_mixed else None), has_mixed, (not has_mixed)


def _build_mix_alternate_configs(config: MixConfig, root: Path, cat_label: str, ani_label: str, common: dict):
    cat_params = Path(config.cationize_parameters_dir).resolve()
    ani_params = Path(config.anionize_parameters_dir).resolve()
    mixed_params, allow_mixed, exclude_bivalent = _resolve_mix_bivalent_policy(config)
    cat_cfg = WorkflowConfig(
        output_dir=root,
        parameters_dir=cat_params,
        companion_parameters_dir=ani_params,
        mixed_parameters_dir=mixed_params,
        mode='cationize',
        apbs=config.apbs,
        probe_radius_A=config.cationize_probe_radius_A,
        topology_path=config.topology_path,
        coordinates_path=config.coordinates_path,
        pdb_path=config.pdb_path,
        percentages=(cat_label,),
        solver=config.solver,
        site_order_path=config.cationize_site_order_path,
        exclude_bivalent_termini=exclude_bivalent,
        allow_mixed_templates=allow_mixed,
        **{**common, 'relaxed_ranking': True},
    )
    ani_cfg = WorkflowConfig(
        output_dir=root,
        parameters_dir=ani_params,
        companion_parameters_dir=cat_params,
        mixed_parameters_dir=mixed_params,
        mode='anionize',
        apbs=None,
        probe_radius_A=config.anionize_probe_radius_A,
        topology_path=config.topology_path,
        coordinates_path=config.coordinates_path,
        pdb_path=config.pdb_path,
        percentages=(ani_label,),
        solver='coulomb',
        site_order_path=config.anionize_site_order_path,
        exclude_bivalent_termini=exclude_bivalent,
        allow_mixed_templates=allow_mixed,
        **{**common, 'relaxed_ranking': True},
    )
    return cat_cfg, ani_cfg, cat_params, ani_params, mixed_params, allow_mixed, exclude_bivalent


def _run_mix_alternate(config: MixConfig, root: Path, cat_label: str, ani_label: str, common: dict, *,
                       cat_cfg: WorkflowConfig | None = None, ani_cfg: WorkflowConfig | None = None):
    if cat_cfg is None or ani_cfg is None:
        cat_cfg, ani_cfg, cat_params, ani_params, mixed_params, allow_mixed, exclude_bivalent = _build_mix_alternate_configs(
            config, root, cat_label, ani_label, common
        )
    else:
        cat_params = Path(cat_cfg.parameters_dir).resolve()
        ani_params = Path(ani_cfg.parameters_dir).resolve()
        mixed_params, allow_mixed, exclude_bivalent = _resolve_mix_bivalent_policy(config)

    raw_cat_replay = site_selection.read_site_order(config.cationize_site_order_path) if config.cationize_site_order_path is not None else None
    raw_ani_replay = site_selection.read_site_order(config.anionize_site_order_path) if config.anionize_site_order_path is not None else None

    pdb_report = None
    if config.pdb_path is not None:
        from .preflight import check_pdb
        pdb_report = check_pdb(config.pdb_path)
        if not pdb_report['ok']:
            raise WorkflowError('PDB check failed: ' + '; '.join(i['message'] for i in pdb_report['issues'] if i['severity'] == 'error'))

    internal = root / 'internal'
    internal.mkdir(exist_ok=True)
    baseline = internal / 'baseline'
    steps_root = internal / 'steps'
    steps_root.mkdir(exist_ok=True)

    with (root / '.run.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise WorkflowError('This output directory already has an active workflow') from exc

        from .residue_library import export_residue_library
        (root / 'residue_templates').mkdir(exist_ok=True)
        export_residue_library(cat_params, root / 'residue_templates' / 'cationize', mode='cationize')
        export_residue_library(ani_params, root / 'residue_templates' / 'anionize', mode='anionize')
        if mixed_params is not None:
            export_residue_library(mixed_params, root / 'residue_templates' / 'mixed', mode='mixed')

        if not (baseline / 'STEP_COMPLETE.json').is_file():
            structure, system = _initial_structure(cat_cfg, pdb_report=pdb_report)
            cat_info = _inspect(structure, cat_cfg)
            ani_info = _inspect(structure, ani_cfg)
            excluded_bivalent = _bivalent_summary(cat_info) if exclude_bivalent else []
            if excluded_bivalent:
                LOG.info(
                    'Mixed mode: excluding %d bivalent terminal residue(s) (%s) because mixed bivalent library is absent',
                    len(excluded_bivalent),
                    ', '.join(f"{r['chain']}:{r['residue'] or r['residue_ordinal']}({r['residue_name']})" for r in excluded_bivalent),
                )
            cat_initial = _active_modified_count(cat_info, 'cationize')
            ani_initial = _active_modified_count(ani_info, 'anionize')
            total_cat = cat_initial + len(cat_info.candidates)
            total_ani = ani_initial + len(ani_info.candidates)
            target_cat = stage_counts(total_cat, (cat_label,))[-1][1]
            target_ani = stage_counts(total_ani, (ani_label,))[-1][1]
            if target_cat < cat_initial or target_ani < ani_initial:
                raise WorkflowError('A requested percentage is below the already modified input group count')
            schedule = _alternate_schedule(target_cat - cat_initial, target_ani - ani_initial, start_with=config.start_with)
            reference = _native_reference(cat_info, config.restraint_atoms)
            expected_ref = dict(
                mode='mixed',
                order='alternate',
                positions=reference,
                total_carboxyl_groups=total_cat,
                total_amine_groups=total_ani,
                initial_cationized_groups=cat_initial,
                initial_anionized_groups=ani_initial,
                target_cationized_groups=target_cat,
                target_anionized_groups=target_ani,
                excluded_bivalent_residues=excluded_bivalent,
                schedule=schedule,
            )
            ref_path = root / 'REFERENCE.json'
            if ref_path.is_file():
                if json.loads(ref_path.read_text(encoding='utf-8')) != expected_ref:
                    raise WorkflowError('Native reference positions or alternating schedule changed')
            else:
                _json(ref_path, expected_ref, compact=True)
            if baseline.exists():
                if baseline.is_symlink() or not baseline.is_dir():
                    raise WorkflowError('Unsafe incomplete baseline')
                failed = _attempt_directory(internal / 'partial_baselines', 0)
                baseline.rename(failed / 'checkpoint')
            attempt = _attempt_directory(internal / 'baseline_attempts', 0)
            baseline_audit = attempt / 'protonation'
            LOG.info('Preparing mixed baseline: %s restrained minimization with %s', config.engine, config.force_field)
            structure, baseline_minimum = _minimize(
                structure, cat_cfg, _reference_positions(cat_info, reference), attempt / 'minimum',
                reference=reference,
            )
            structure, protonation = _protonate(structure, baseline_audit, cat_cfg, reference)
            structure, system = _vacuum_system(
                structure, cat_params, config.force_field, mode='cationize',
                extra_folder=ani_params, mixed_folder=mixed_params,
            )
            cat_info = _inspect(structure, cat_cfg)
            used_map = _used_templates(
                cat_info, cat_params, mode='cationize',
                companion_dir=ani_params, mixed_dir=mixed_params,
            )
            template_hashes = {
                (name if owner_mode == 'cationize' else f'{owner_mode}:{name}'): _sha(lib_path)
                for (owner_mode, name), lib_path in used_map.items()
            }
            baseline_meta = dict(
                mode='cationize',
                step=0,
                modified_groups=cat_initial,
                reference_sha256=_sha(root / 'REFERENCE.json'),
                template_hashes=template_hashes,
                protein_charge_e=float(cat_info.charges_e.sum()),
                protonation=_checkpoint_protonation(protonation),
                baseline_minimization=baseline_minimum,
                force_field=config.force_field,
                parameters_dir=str(cat_params),
                companion_parameters_dir=str(ani_params),
                mixed_parameters_dir=str(mixed_params) if mixed_params is not None else None,
            )
            _save_checkpoint(
                structure, system, baseline, baseline_meta,
                formats=config.formats, force_field=config.force_field,
                audit_directory=baseline_audit, preflight=pdb_report, mode='cationize',
            )

        baseline_record = json.loads((baseline / 'STEP_COMPLETE.json').read_text())
        if _sha(root / 'REFERENCE.json') != baseline_record['reference_sha256']:
            raise WorkflowError('Native reference positions or alternating schedule changed')
        ref_record = json.loads((root / 'REFERENCE.json').read_text())
        reference = ref_record['positions']
        total_cat = int(ref_record['total_carboxyl_groups'])
        total_ani = int(ref_record['total_amine_groups'])
        schedule = list(ref_record['schedule'])
        excluded_bivalent = list(ref_record.get('excluded_bivalent_residues', []))

        checkpoints = [baseline]
        checkpoints.extend(path.parent for path in sorted(steps_root.glob('*/checkpoint/STEP_COMPLETE.json')))
        committed = {}
        for checkpoint in checkpoints:
            record = json.loads((checkpoint / 'STEP_COMPLETE.json').read_text())
            verify_artifacts(checkpoint, record['artifacts'])
            step = record['step']
            if step in committed:
                raise WorkflowError('Duplicate committed step; output history is ambiguous')
            if step:
                if record.get('mode') == 'cationize' and 'field_artifacts' in record:
                    verify_artifacts(checkpoint.parent / 'pb', record['field_artifacts'])
                if _sha(checkpoint.parent / 'ranking.json') != record['ranking_sha256']:
                    raise WorkflowError('Committed ranking changed')
                library = Path(record['library_path'])
                if not library.is_file() or _sha(library) != record['library_sha256']:
                    raise WorkflowError('A previously used residue library changed')
            for key, expected_hash in record.get('template_hashes', {}).items():
                if ':' in key:
                    owner_mode, name = key.split(':', 1)
                else:
                    owner_mode, name = record.get('mode', 'cationize'), key
                if owner_mode == 'mixed':
                    lib_dir = mixed_params
                elif owner_mode == 'cationize':
                    lib_dir = cat_params
                else:
                    lib_dir = ani_params
                lib_file = None if lib_dir is None else (lib_dir / f'{name}.lib')
                if lib_file is None or not lib_file.is_file() or _sha(lib_file) != expected_hash:
                    raise WorkflowError(f'A previously used residue library changed: {key}')
            committed[step] = (checkpoint, record)
        if sorted(committed) != list(range(max(committed) + 1)):
            raise WorkflowError('Committed step history has a gap')

        baseline_structure, _, _ = _read_checkpoint(baseline, mode='cationize')
        try:
            cat_replay = (
                site_selection.resolve_site_order(raw_cat_replay, _inspect(baseline_structure, cat_cfg), mode='cationize')
                if raw_cat_replay is not None else None
            )
            ani_replay = (
                site_selection.resolve_site_order(raw_ani_replay, _inspect(baseline_structure, ani_cfg), mode='anionize')
                if raw_ani_replay is not None else None
            )
        except ValueError as exc:
            raise WorkflowError(str(exc)) from exc

        cat_seen = 0
        ani_seen = 0
        for number in sorted(committed):
            if not number:
                continue
            record = committed[number][1]
            rec_mode = record.get('mode')
            cid = record['selection']['candidate_id']
            if rec_mode == 'cationize':
                if cat_replay is not None and cat_seen < len(cat_replay) and cid != cat_replay[cat_seen]:
                    raise WorkflowError(f'Committed cationize step {number} differs from the site order file')
                cat_seen += 1
            elif rec_mode == 'anionize':
                if ani_replay is not None and ani_seen < len(ani_replay) and cid != ani_replay[ani_seen]:
                    raise WorkflowError(f'Committed anionize step {number} differs from the site order file')
                ani_seen += 1

        step = max(committed)
        latest, latest_record = committed[step]
        structure, system, _ = _read_checkpoint(latest, mode=latest_record.get('mode', 'cationize'))

        cat_step_idx = sum(1 for s in range(1, step + 1) if committed[s][1].get('mode') == 'cationize')
        ani_step_idx = sum(1 for s in range(1, step + 1) if committed[s][1].get('mode') == 'anionize')

        for next_step in range(step + 1, len(schedule) + 1):
            step_mode = schedule[next_step - 1]
            step_cfg = cat_cfg if step_mode == 'cationize' else ani_cfg
            step_total = total_cat if step_mode == 'cationize' else total_ani
            if step_mode == 'cationize':
                forced = cat_replay[cat_step_idx] if (cat_replay is not None and cat_step_idx < len(cat_replay)) else None
            else:
                forced = ani_replay[ani_step_idx] if (ani_replay is not None and ani_step_idx < len(ani_replay)) else None
            info = _inspect(structure, step_cfg)
            LOG.info('Alternate step %d/%d [%s]', next_step, len(schedule), step_mode)
            structure, system, latest, latest_record = _one_step(
                structure, info, next_step, step_total, steps_root, step_cfg, reference,
                previous_protonation=latest_record.get('protonation', {}).get('history', {}),
                export=config.export_every_step or next_step == len(schedule),
                forced_site=forced,
                planned=None,
            )
            committed[next_step] = (latest, latest_record)
            if step_mode == 'cationize':
                cat_step_idx += 1
            else:
                ani_step_idx += 1
            _write_mix_site_order(root, committed)

        if len(committed) > 1:
            _write_mix_site_order(root, committed)
            cat_rows = [committed[s][1]['selection'] for s in sorted(committed) if s and committed[s][1].get('mode') == 'cationize']
            ani_rows = [committed[s][1]['selection'] for s in sorted(committed) if s and committed[s][1].get('mode') == 'anionize']
            if cat_rows:
                cat_target = root / 'SITE_ORDER_CATIONIZE.csv'
                if cat_target.is_symlink():
                    raise WorkflowError('Unsafe symlink at SITE_ORDER_CATIONIZE.csv')
                fd, tmp = _checkpoints._open_unique_temp(root, '.SITE_ORDER_CATIONIZE.csv')
                try:
                    with os.fdopen(fd, 'w', encoding='utf-8') as fh:
                        fh.write(site_selection.render_site_order(cat_rows, mode='cationize', renumber=True))
                    tmp.replace(cat_target)
                except BaseException:
                    tmp.unlink(missing_ok=True)
                    raise
            if ani_rows:
                ani_target = root / 'SITE_ORDER_ANIONIZE.csv'
                if ani_target.is_symlink():
                    raise WorkflowError('Unsafe symlink at SITE_ORDER_ANIONIZE.csv')
                fd, tmp = _checkpoints._open_unique_temp(root, '.SITE_ORDER_ANIONIZE.csv')
                try:
                    with os.fdopen(fd, 'w', encoding='utf-8') as fh:
                        fh.write(site_selection.render_site_order(ani_rows, mode='anionize', renumber=True))
                    tmp.replace(ani_target)
                except BaseException:
                    tmp.unlink(missing_ok=True)
                    raise

        final_label = f'alt_cat{cat_label}_ani{ani_label}'
        _export_stage(root, '0', baseline, dict(
            mode='mixed', stage='baseline', order='alternate',
            requested_cationize_percent='0', requested_anionize_percent='0',
        ))
        _export_stage(root, final_label, latest, dict(
            mode='mixed', stage='final', order='alternate',
            requested_cationize_percent=cat_label, requested_anionize_percent=ani_label,
            cationized_groups=int(ref_record['target_cationized_groups']),
            total_carboxyl_groups=total_cat,
            anionized_groups=int(ref_record['target_anionized_groups']),
            total_amine_groups=total_ani,
        ))

        completed = dict(
            mode='mixed',
            order='alternate',
            start_with=normalize_mode(config.start_with),
            requested_cationize_percent=cat_label,
            requested_anionize_percent=ani_label,
            cationized_groups=int(ref_record['target_cationized_groups']),
            total_carboxyl_groups=total_cat,
            anionized_groups=int(ref_record['target_anionized_groups']),
            total_amine_groups=total_ani,
            excluded_bivalent_residues=excluded_bivalent,
            native_charge_e=baseline_record['protein_charge_e'],
            stage1_charge_e=None,
            final_charge_e=latest_record['protein_charge_e'],
            stages=['0', final_label],
            schedule=schedule,
            scientific_note=_MIX_SCIENTIFIC_NOTE,
        )
        if not (root / 'MIX_COMPLETE.json').exists():
            _json(root / 'MIX_COMPLETE.json', completed)
        return completed


def run_mix(config: MixConfig):
    """Run a mixed cationization + anionization workflow in one output directory."""
    from .catalog import use_parameter_libraries
    mixed_params, _, _ = _resolve_mix_bivalent_policy(config)
    with use_parameter_libraries(
        cationize=config.cationize_parameters_dir,
        anionize=config.anionize_parameters_dir,
        mixed=mixed_params,
    ):
        return _run_mix_impl(config)


def _run_mix_impl(config: MixConfig):
    if config.order not in {'cationize-first', 'anionize-first', 'alternate'}:
        raise ValueError("order must be 'cationize-first', 'anionize-first', or 'alternate'")
    start_with = normalize_mode(config.start_with)
    cat_label = _parse_single_percent(config.cationize_percent, 'cationize_percent')
    ani_label = _parse_single_percent(config.anionize_percent, 'anionize_percent')
    raw_root = Path(config.output_dir)
    if raw_root.is_symlink():
        raise WorkflowError('Output directories must not be symlinks')
    root = raw_root.resolve()
    mixed_params, allow_mixed, exclude_bivalent = _resolve_mix_bivalent_policy(config)
    common = dict(
        sampling_spacing_A=config.sampling_spacing_A,
        keep_maps=config.keep_maps,
        platform=config.platform,
        restraint_kcal_A2=config.restraint_kcal_A2,
        restraint_atoms=config.restraint_atoms,
        tolerance_kcal_A=config.tolerance_kcal_A,
        max_iterations=config.max_iterations,
        beam_width=config.beam_width,
        force_field=config.force_field,
        engine=config.engine,
        engine_executable=config.engine_executable,
        pbsa_nonlinear=config.pbsa_nonlinear,
        protonation=config.protonation,
        pH=config.pH,
        formats=tuple(config.formats),
        sphere_radius_A=config.sphere_radius_A,
        threads=config.threads,
        export_every_step=config.export_every_step,
        relaxed_ranking=config.relaxed_ranking,
    )
    alt_cat_cfg, alt_ani_cfg, _, _, _, _, _ = _build_mix_alternate_configs(
        config, root, cat_label, ani_label, common
    )
    cat_sig = validate_inputs(replace(
        alt_cat_cfg,
        output_dir=root / 'internal' / '_validate_cat',
        relaxed_ranking=True if config.order == 'alternate' else config.relaxed_ranking,
    ))
    ani_sig = validate_inputs(replace(
        alt_ani_cfg,
        output_dir=root / 'internal' / '_validate_ani',
        relaxed_ranking=True if config.order == 'alternate' else config.relaxed_ranking,
    ))
    mixed_bundle_hashes = (
        {
            p.name: _sha(p) for p in sorted(mixed_params.iterdir())
            if p.is_file() and p.suffix in {'.lib', '.json', '.xml', '.csv', '.frcmod'}
        }
        if mixed_params is not None and mixed_params.is_dir() else None
    )
    mix_signature = dict(
        schema_version=4,
        mode='mixed',
        order=config.order,
        start_with=start_with if config.order == 'alternate' else None,
        allow_mixed_templates=allow_mixed,
        exclude_bivalent_termini=exclude_bivalent,
        cationize_percent=cat_label,
        anionize_percent=ani_label,
        force_field=config.force_field,
        engine=config.engine,
        solver=config.solver,
        platform=config.platform,
        threads=config.threads,
        protonation=config.protonation,
        pH=float(config.pH),
        restraint_atoms=config.restraint_atoms,
        formats=list(config.formats),
        mixed_parameters_dir=str(mixed_params) if mixed_params is not None else None,
        mixed_parameter_bundle_sha256=mixed_bundle_hashes,
        cationize_signature=cat_sig,
        anionize_signature=ani_sig,
    )
    if root.exists():
        marker = root / 'MIX_RUN.json'
        if not root.is_dir() or marker.is_symlink() or not marker.is_file():
            raise WorkflowError('Existing output is not a recognized mixed run; use a new directory')
        if json.loads(marker.read_text()) != mix_signature:
            raise WorkflowError('Existing mixed run inputs or settings differ; use a new output directory')
    else:
        root.mkdir(parents=True)
        try:
            _json(root / 'MIX_RUN.json', mix_signature)
        except BaseException:
            try:
                root.rmdir()
            except OSError:
                pass
            raise

    if config.order == 'alternate':
        return _run_mix_alternate(
            config, root, cat_label, ani_label, common,
            cat_cfg=alt_cat_cfg, ani_cfg=alt_ani_cfg,
        )

    first_mode, second_mode = (
        ('cationize', 'anionize') if config.order == 'cationize-first' else ('anionize', 'cationize')
    )
    pct_by_mode = {'cationize': cat_label, 'anionize': ani_label}
    params_by_mode = {
        'cationize': Path(config.cationize_parameters_dir).resolve(),
        'anionize': Path(config.anionize_parameters_dir).resolve(),
    }
    probe_by_mode = {
        'cationize': config.cationize_probe_radius_A,
        'anionize': config.anionize_probe_radius_A,
    }
    order_by_mode = {
        'cationize': config.cationize_site_order_path,
        'anionize': config.anionize_site_order_path,
    }

    internal = root / 'internal'
    internal.mkdir(exist_ok=True)
    stage1_dir = internal / f'stage1_{first_mode}'
    stage2_dir = internal / f'stage2_{second_mode}'

    LOG.info('Mixed stage 1/2: %s to %s%%', first_mode, pct_by_mode[first_mode])
    stage1_cfg = WorkflowConfig(
        output_dir=stage1_dir,
        parameters_dir=params_by_mode[first_mode],
        companion_parameters_dir=params_by_mode[second_mode],
        mixed_parameters_dir=mixed_params,
        mode=first_mode,
        apbs=config.apbs if first_mode == 'cationize' else None,
        probe_radius_A=probe_by_mode[first_mode],
        topology_path=config.topology_path,
        coordinates_path=config.coordinates_path,
        pdb_path=config.pdb_path,
        percentages=(pct_by_mode[first_mode],),
        solver=config.solver if first_mode == 'cationize' else 'coulomb',
        site_order_path=order_by_mode[first_mode],
        exclude_bivalent_termini=exclude_bivalent,
        allow_mixed_templates=allow_mixed,
        **common,
    )
    stage1_res = run(stage1_cfg)

    stage1_target_dir = stage1_dir / pct_by_mode[first_mode]
    LOG.info('Mixed stage 2/2: %s to %s%% (starting from %s %s%%)',
             second_mode, pct_by_mode[second_mode], first_mode, pct_by_mode[first_mode])
    stage2_cfg = WorkflowConfig(
        output_dir=stage2_dir,
        parameters_dir=params_by_mode[second_mode],
        companion_parameters_dir=params_by_mode[first_mode],
        mixed_parameters_dir=mixed_params,
        mode=second_mode,
        apbs=config.apbs if second_mode == 'cationize' else None,
        probe_radius_A=probe_by_mode[second_mode],
        topology_path=stage1_target_dir / 'system.xml',
        coordinates_path=stage1_target_dir / 'state.json',
        pdb_path=None,
        percentages=(pct_by_mode[second_mode],),
        solver=config.solver if second_mode == 'cationize' else 'coulomb',
        site_order_path=order_by_mode[second_mode],
        exclude_bivalent_termini=exclude_bivalent,
        allow_mixed_templates=allow_mixed,
        **common,
    )
    stage2_res = run(stage2_cfg)

    from .residue_library import export_residue_library
    (root / 'residue_templates').mkdir(exist_ok=True)
    export_residue_library(params_by_mode['cationize'], root / 'residue_templates' / 'cationize', mode='cationize')
    export_residue_library(params_by_mode['anionize'], root / 'residue_templates' / 'anionize', mode='anionize')
    if mixed_params is not None:
        export_residue_library(mixed_params, root / 'residue_templates' / 'mixed', mode='mixed')

    baseline_stage = json.loads((stage1_dir / '0' / 'STAGE_COMPLETE.json').read_text())
    stage1_stage = json.loads((stage1_target_dir / 'STAGE_COMPLETE.json').read_text())
    stage2_target_dir = stage2_dir / pct_by_mode[second_mode]
    stage2_stage = json.loads((stage2_target_dir / 'STAGE_COMPLETE.json').read_text())

    baseline_ckpt = stage1_dir / baseline_stage['source_checkpoint']
    stage1_ckpt = stage1_dir / stage1_stage['source_checkpoint']
    stage2_ckpt = stage2_dir / stage2_stage['source_checkpoint']

    baseline_struct, _, _ = _read_checkpoint(baseline_ckpt, mode=first_mode)
    excluded_bivalent = (
        _bivalent_summary(inspect_structure(baseline_struct, mode=first_mode, exclude_bivalent_termini=True))
        if exclude_bivalent else []
    )

    short = {'cationize': 'cat', 'anionize': 'ani'}
    stage1_label = f'{short[first_mode]}{pct_by_mode[first_mode]}'
    final_label = f'{stage1_label}_{short[second_mode]}{pct_by_mode[second_mode]}'

    _export_stage(root, '0', baseline_ckpt, dict(
        mode='mixed', stage='baseline', requested_cationize_percent='0', requested_anionize_percent='0',
    ))
    _export_stage(root, stage1_label, stage1_ckpt, dict(
        mode='mixed', stage='stage1', chemistry=first_mode,
        requested_percent=pct_by_mode[first_mode],
        modified_groups=stage1_res['final_modified_groups'],
        total_groups=stage1_res['total_groups'],
    ))
    _export_stage(root, final_label, stage2_ckpt, dict(
        mode='mixed', stage='final', order=config.order,
        requested_cationize_percent=cat_label, requested_anionize_percent=ani_label,
        cationized_groups=(stage1_res if first_mode == 'cationize' else stage2_res)['final_modified_groups'],
        total_carboxyl_groups=(stage1_res if first_mode == 'cationize' else stage2_res)['total_groups'],
        anionized_groups=(stage1_res if first_mode == 'anionize' else stage2_res)['final_modified_groups'],
        total_amine_groups=(stage1_res if first_mode == 'anionize' else stage2_res)['total_groups'],
    ))

    for mode_name, sdir in ((first_mode, stage1_dir), (second_mode, stage2_dir)):
        src_csv = sdir / 'SITE_ORDER.csv'
        if src_csv.is_file() and not src_csv.is_symlink():
            dst_csv = root / f'SITE_ORDER_{mode_name.upper()}.csv'
            if dst_csv.is_symlink():
                raise WorkflowError(f'Unsafe symlink at {dst_csv.name}')
            fd, tmp = _checkpoints._open_unique_temp(root, f'.{dst_csv.name}')
            try:
                with os.fdopen(fd, 'wb') as fh:
                    fh.write(src_csv.read_bytes())
                tmp.replace(dst_csv)
            except BaseException:
                tmp.unlink(missing_ok=True)
                raise

    cat_res = stage1_res if first_mode == 'cationize' else stage2_res
    ani_res = stage1_res if first_mode == 'anionize' else stage2_res
    completed = dict(
        mode='mixed',
        order=config.order,
        requested_cationize_percent=cat_label,
        requested_anionize_percent=ani_label,
        cationized_groups=cat_res['final_modified_groups'],
        total_carboxyl_groups=cat_res['total_groups'],
        anionized_groups=ani_res['final_modified_groups'],
        total_amine_groups=ani_res['total_groups'],
        excluded_bivalent_residues=excluded_bivalent,
        native_charge_e=baseline_stage['protein_charge_e'],
        stage1_charge_e=stage1_stage['protein_charge_e'],
        final_charge_e=stage2_stage['protein_charge_e'],
        stages=['0', stage1_label, final_label],
        scientific_note=_MIX_SCIENTIFIC_NOTE,
    )
    if not (root / 'MIX_COMPLETE.json').exists():
        _json(root / 'MIX_COMPLETE.json', completed)
    return completed
