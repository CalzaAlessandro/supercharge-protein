"""Atomic JSON writers, hash-verified checkpoints, and stage publication."""
from __future__ import annotations

import hashlib
import json
import logging
import os
from pathlib import Path
import secrets
import shutil

import numpy as np

from . import builder, site_selection
from ._hashing import sha256_file as _sha
from .topology import inspect_structure

LOG = logging.getLogger(__name__)


def _open_unique_temp(directory: Path, prefix: str):
    """Create a unique temp file honoring the process umask without mutating os.umask()."""
    for _ in range(100):
        candidate = directory / f'{prefix}.{secrets.token_hex(6)}.tmp'
        try:
            fd = os.open(candidate, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o666)
            return fd, candidate
        except FileExistsError:
            continue
    raise FileExistsError(f'Could not allocate temporary file in {directory}')


def write_json(path, value, *, compact=False):
    """Write ``value`` atomically via a temp file without overwriting existing targets."""
    path = Path(path)
    if path.exists() or path.is_symlink():
        raise FileExistsError(path)
    fd, temporary = _open_unique_temp(path.parent, '.' + path.name)
    try:
        with os.fdopen(fd, 'w', encoding='utf-8') as handle:
            if compact:
                json.dump(value, handle, separators=(',', ':'), allow_nan=False)
            else:
                json.dump(value, handle, indent=2, allow_nan=False)
            handle.write('\n')
        try:
            os.link(temporary, path)
        except OSError as exc:
            if isinstance(exc, FileExistsError):
                raise
            if path.exists() or path.is_symlink():
                raise FileExistsError(path) from exc
            temporary.replace(path)
        else:
            try:
                temporary.unlink()
            except OSError:
                pass
    except BaseException:
        try:
            temporary.unlink()
        except OSError:
            pass
        raise


def verify_artifacts(directory, hashes):
    """Verify committed relative paths without following any symlink component."""
    from .workflow import WorkflowError

    directory = Path(directory)
    for name, expected in hashes.items():
        path = directory / name
        relative = Path(name)
        unsafe = relative.is_absolute() or not relative.parts or any(p in {'.', '..'} for p in relative.parts)
        unsafe = unsafe or directory.is_symlink() or any(
            directory.joinpath(*relative.parts[:i]).is_symlink()
            for i in range(1, len(relative.parts) + 1)
        )
        if unsafe or not path.is_file() or _sha(path) != expected:
            raise WorkflowError(f'Checkpoint artifact is missing, unsafe, or changed: {path}')


def attempt_directory(root, step):
    """Allocate a fresh numbered attempt directory under ``root``."""
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    index = 1
    while True:
        directory = root / f'{step:06d}_attempt{index:03d}'
        try:
            directory.mkdir()
            return directory
        except FileExistsError:
            index += 1


def copy_artifact(source, destination):
    """Copy an immutable artifact into a stage folder so external edits cannot mutate checkpoints."""
    shutil.copy2(source, destination)


def save_checkpoint(structure, system, directory, metadata, *,
                    formats=None, force_field='ff14SB', audit_directory=None,
                    preflight=None, vacuum_fn=None, mode=None):
    """Persist one hash-verified structural, physical, and optional export checkpoint."""
    from openmm import XmlSerializer
    from .modes import infer_mode_from_library

    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=False)
    resolved_mode = mode or metadata.get('mode') or infer_mode_from_library(metadata.get('parameters_dir'))
    info = inspect_structure(structure, mode=resolved_mode)
    pdb, graph = builder.export_mutation_pdb(structure)
    (directory / 'protein.pdb').write_text(pdb)
    (directory / 'system.xml').write_text(XmlSerializer.serialize(system))
    graph['requires_parameterization'] = False
    write_json(
        directory / 'state.json',
        dict(
            graph=graph,
            masses=[float(a.mass) for a in structure.atoms],
            pb_radii_A=info.pb_radii_A.tolist(),
            lj_radii_A=info.lj_radii_A.tolist(),
        ),
        compact=True,
    )
    files = ['protein.pdb', 'system.xml', 'state.json']
    record = dict(metadata)
    record.setdefault('mode', resolved_mode)
    if formats is not None:
        from .exports import export_system
        extra_folder = metadata.get('companion_parameters_dir')
        mixed_folder = metadata.get('mixed_parameters_dir')
        if vacuum_fn is None:
            from .parameter_assignment import parameterize
            physical, _ = parameterize(
                structure, metadata['parameters_dir'], force_field=force_field,
                mode=resolved_mode, extra_folder=extra_folder, mixed_folder=mixed_folder,
            )
        else:
            physical, _ = vacuum_fn(
                structure, metadata['parameters_dir'], force_field,
                mode=resolved_mode, extra_folder=extra_folder, mixed_folder=mixed_folder,
            )
        record['physical_exports'] = export_system(
            physical, directory / 'exports', formats=formats or ('amber',), force_field=force_field
        )
        files.extend(str(p.relative_to(directory)) for p in sorted((directory / 'exports').rglob('*')) if p.is_file())
    if audit_directory is not None and Path(audit_directory).is_dir():
        shutil.copytree(audit_directory, directory / 'protonation')
        files.extend(str(p.relative_to(directory)) for p in sorted((directory / 'protonation').rglob('*')) if p.is_file())
    if preflight is not None:
        write_json(directory / 'PDB_CHECK.json', preflight, compact=True)
        files.append('PDB_CHECK.json')
    record['artifacts'] = {name: _sha(directory / name) for name in files}
    write_json(directory / 'STEP_COMPLETE.json', record, compact=True)
    return record


def read_checkpoint(directory, *, mode=None):
    """Load and hash-verify one committed checkpoint into ``(structure, system, marker)``."""
    import parmed
    from openmm import XmlSerializer, unit
    from .modes import infer_mode_from_library
    from .workflow import WorkflowError

    directory = Path(directory)
    marker_path = directory / 'STEP_COMPLETE.json'
    if directory.is_symlink() or marker_path.is_symlink() or not marker_path.is_file():
        raise WorkflowError(f'Checkpoint marker is missing or unsafe: {marker_path}')
    marker = json.loads(marker_path.read_text(encoding='utf-8'))
    verify_artifacts(directory, marker['artifacts'])
    state = json.loads((directory / 'state.json').read_text(encoding='utf-8'))
    graph = state['graph']
    untyped = parmed.Structure()
    for source in graph['residues']:
        residue = parmed.Residue(
            source['name'], source['source_number'], chain=source['chain'],
            insertion_code=source['insertion_code'], segid=source['segid'],
            list=untyped.residues,
        )
        untyped.residues.append(residue)
    if len(graph['atoms']) != len(state['masses']):
        raise WorkflowError('Checkpoint atom and mass counts disagree')
    for atom, mass in zip(graph['atoms'], state['masses'], strict=True):
        created = parmed.Atom(name=atom['name'], atomic_number=atom['atomic_number'], mass=mass)
        untyped.residues[atom['residue']].add_atom(created)
        untyped.atoms.append(created)
    for i, j, order in graph['bonds']:
        untyped.bonds.append(parmed.Bond(untyped.atoms[i], untyped.atoms[j], order=order))
    system = XmlSerializer.deserialize((directory / 'system.xml').read_text(encoding='utf-8'))
    structure = parmed.openmm.load_topology(
        untyped.topology, system, xyz=np.array(graph['coordinates_A']) * unit.angstrom
    )
    if len(graph['residues']) != len(structure.residues) or len(structure.atoms) != len(state['pb_radii_A']):
        raise WorkflowError('Checkpoint topology and PB radii counts disagree')
    for source, residue in zip(graph['residues'], structure.residues, strict=True):
        residue.name = source['name']
        residue.number = source['source_number']
        residue.chain = source['chain']
        residue.insertion_code = source['insertion_code']
        residue.segid = source['segid']
        residue.ter = source['declared_ter']
    for atom, radius in zip(structure.atoms, state['pb_radii_A'], strict=True):
        atom.solvent_radius = radius
    resolved_mode = mode or marker.get('mode') or infer_mode_from_library(marker.get('parameters_dir'))
    info = inspect_structure(structure, mode=resolved_mode)
    if (not np.allclose(info.charges_e, [a['charge_e'] for a in graph['atoms']], atol=1e-8, rtol=0)
            or not np.allclose(info.lj_radii_A, state['lj_radii_A'], atol=1e-8, rtol=0)):
        raise WorkflowError('XML/JSON checkpoint physical parameters disagree')
    return structure, system, marker


def _copy_and_hash(source: Path, destination: Path) -> str:
    """Copy ``source`` to ``destination`` while computing SHA-256 in a single streaming pass."""
    digest = hashlib.sha256()
    with source.open('rb') as src, destination.open('wb') as dst:
        while chunk := src.read(1 << 20):
            dst.write(chunk)
            digest.update(chunk)
    shutil.copystat(source, destination)
    return digest.hexdigest()


def export_stage(root, label, checkpoint, metadata, *, copy_fn=None):
    """Publish one verified checkpoint cleanly into top-level stage ``root/label``."""
    from .workflow import WorkflowError

    root = Path(root)
    checkpoint = Path(checkpoint)
    destination = root / label
    if destination.is_symlink():
        raise WorkflowError('Unsafe incomplete stage export')
    if destination.exists():
        marker = destination / 'STAGE_COMPLETE.json'
        if marker.is_symlink() or not marker.is_file():
            if not destination.is_dir():
                raise WorkflowError('Unsafe incomplete stage export')
            failed = attempt_directory(root / 'internal' / 'partial_exports', 0)
            destination.rename(failed / str(label))
            return export_stage(root, label, checkpoint, metadata, copy_fn=copy_fn)
        saved = json.loads(marker.read_text(encoding='utf-8'))
        verify_artifacts(destination, saved['artifacts'])
        if saved['checkpoint_sha256'] != _sha(checkpoint / 'STEP_COMPLETE.json'):
            raise WorkflowError('Stage export points to a different checkpoint')
        return saved
    staging = attempt_directory(root / 'internal' / 'stage_exports', 0)
    source = json.loads((checkpoint / 'STEP_COMPLETE.json').read_text(encoding='utf-8'))
    verify_artifacts(checkpoint, source['artifacts'])
    artifact_hashes = {}
    for name in source['artifacts']:
        target_file = staging / name
        target_file.parent.mkdir(parents=True, exist_ok=True)
        if copy_fn is None or copy_fn is copy_artifact:
            artifact_hashes[name] = _copy_and_hash(checkpoint / name, target_file)
        else:
            copy_fn(checkpoint / name, target_file)
            artifact_hashes[name] = _sha(target_file)
    result = dict(
        metadata,
        checkpoint_sha256=_sha(checkpoint / 'STEP_COMPLETE.json'),
        source_checkpoint=str(checkpoint.relative_to(root)),
        protein_charge_e=source['protein_charge_e'],
        checkpoint_metadata=source,
        artifacts=artifact_hashes,
    )
    write_json(staging / 'STAGE_COMPLETE.json', result, compact=True)
    staging.rename(destination)
    LOG.info('Saved %s%% checkpoint: %s', label, destination)
    return result


def write_site_order(root, committed, *, mode='cationize'):
    """Rewrite ``SITE_ORDER.csv`` atomically from committed steps."""
    path = Path(root) / 'SITE_ORDER.csv'
    fd, temporary = _open_unique_temp(path.parent, '.SITE_ORDER.csv')
    try:
        with os.fdopen(fd, 'w', encoding='utf-8') as handle:
            handle.write(
                site_selection.render_site_order(
                    [committed[step][1]['selection'] for step in sorted(committed) if step],
                    mode=mode,
                )
            )
        temporary.replace(path)
    except BaseException:
        try:
            temporary.unlink()
        except OSError:
            pass
        raise
