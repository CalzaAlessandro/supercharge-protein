"""Copy hash-verified residue OFF libraries into a portable run output."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import tempfile

from .catalog import _ACCEPTED_STATUSES
from .modes import infer_mode_from_library, mode_spec


def export_residue_library(source, destination, *, mode=None):
    source, destination = Path(source), Path(destination)
    resolved_mode = 'mixed' if (mode or '').strip().lower() == 'mixed' else (
        infer_mode_from_library(source, allow_mixed=True) if mode is None else mode
    )
    spec = None if resolved_mode == 'mixed' else mode_spec(resolved_mode)
    manifest_path = source / 'manifest.json'
    if manifest_path.is_symlink() or not manifest_path.is_file():
        raise ValueError(f'Unsafe or missing manifest.json in {source}')
    manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
    accepted = []
    data = {}
    for row in manifest.get('templates', []):
        if row.get('status') not in _ACCEPTED_STATUSES:
            continue
        name = row.get('name', '')
        if len(name) != 3 or not name.isalnum():
            raise ValueError('Invalid residue template name')
        path = source / (name + '.lib')
        if not path.is_file() or path.is_symlink():
            raise ValueError(f'Validated template {name} is missing')
        raw_bytes = path.read_bytes()
        if hashlib.sha256(raw_bytes).hexdigest() != row.get('library_sha256'):
            raise ValueError(f'Validated template {name} hash differs from its manifest')
        accepted.append(name)
        data[path.name] = raw_bytes
    for path in source.iterdir():
        if path.is_file() and not path.is_symlink() and path.suffix in {'.json', '.xml', '.csv', '.frcmod'}:
            data[path.name] = path.read_bytes()
    if resolved_mode == 'mixed':
        text = '''# Mixed bivalent terminal residue templates (ASM, GLM, LYM)

Each NAME.lib is one doubly modified terminal residue in Amber OFF format:
- ASM: N-terminal Asp with succinylated alpha-amine and amidated side chain (q = 0)
- GLM: N-terminal Glu with succinylated alpha-amine and amidated side chain (q = 0)
- LYM: C-terminal Lys with amidated alpha-carboxyl and succinylated side chain (q = 0)

These templates use both JC (cationize_torsions.frcmod) and ZC (anionize_torsions.frcmod)
custom torsion atom types alongside standard Amber protein parameters.
'''
    else:
        if resolved_mode == 'cationize':
            example_line = 'Example: ASC.lib is the internal Asp product; ASX.lib is its N-terminal\ncounterpart.'
            heading = '# Individual cationized residue templates'
        else:
            example_line = 'Example: LSU.lib is the internal succinyl-lysine; LSN.lib is its N-terminal\ncounterpart and ALZ.lib is an N-terminal Ala whose amino group is succinylated.'
            heading = '# Individual succinylated residue templates'
        text = f'''{heading}

Each NAME.lib is one residue in Amber OFF format. The .lib extension is a
filename convention; a duplicate .off file is not required. Original template
bytes and fitted charges are preserved. manifest.json records chemistry,
terminal context, validation status and source hashes.

{example_line} Use the template matching the actual residue and chain context.

These templates use the source Amber type names (including the custom {spec.custom_atom_type}
carbon type defined in {spec.frcmod_name}) and need compatible Amber
force-field parameters. They are distinct from ../25/exports/protein.lib,
which contains the complete protein unit and uses its own printed type map.
Do not combine a raw residue library with unrelated remapped atom types.

The ready-to-use protein files and full numerical parameters are in each
percentage's exports directory. For ff19SB, retain the CMAP information in
the numerical topology or XML/JSON bundle; frcmod alone does not encode CMAP.

The bundled {spec.xml_name} is the ff14SB residue extension. Other
profiles are assigned by supercharge-protein from their native parent contexts.
'''
    data['README.md'] = text.encode()
    record = dict(
        schema_version=1,
        mode=resolved_mode,
        template_count=len(accepted),
        templates=sorted(accepted),
        files_sha256={name: hashlib.sha256(value).hexdigest() for name, value in sorted(data.items())},
    )
    if destination.exists() or destination.is_symlink():
        if destination.is_symlink() or not destination.is_dir():
            raise ValueError('Unsafe existing residue library')
        marker = destination / 'LIBRARY_EXPORT.json'
        if marker.is_symlink() or not marker.is_file() or json.loads(marker.read_text()) != record:
            raise ValueError('Existing residue library manifest differs; no files were overwritten')
        for name, digest in record['files_sha256'].items():
            path = destination / name
            if path.is_symlink() or not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
                raise ValueError(f'Existing residue library file {name} changed or has a hash mismatch')
        return record
    with tempfile.TemporaryDirectory(prefix='.residue-library-', dir=destination.parent) as tmp:
        staged = Path(tmp) / 'library'
        staged.mkdir()
        for name, value in data.items():
            (staged / name).write_bytes(value)
        (staged / 'LIBRARY_EXPORT.json').write_text(json.dumps(record, indent=2) + '\n')
        os.rename(staged, destination)
    return record
