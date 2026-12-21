"""Complete, explicit chemical-state catalogs for cationization, anionization, and custom chemistries."""
from __future__ import annotations

from contextlib import contextmanager
from contextvars import ContextVar
import json
from pathlib import Path

from .modes import normalize_mode

CANONICAL_PARENTS = frozenset({
    'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'CYX', 'CYM', 'GLN', 'GLU', 'GLY',
    'HID', 'HIE', 'HIP', 'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER',
    'THR', 'TRP', 'TYR', 'VAL',
})

SIDE_CHARGE = {'ARG': 1, 'LYS': 1, 'HIP': 1, 'ASP': -1, 'GLU': -1, 'CYM': -1}
_ACCEPTED_STATUSES = frozenset({
    'validated',
    'reused_validated_HSA_template',
    'RESP_capped_Amber_and_OpenMM_validated',
})
_ACTIVE_OVERRIDES: ContextVar[dict[str, dict] | None] = ContextVar('supercharge_catalog_overrides', default=None)

# Cationization: fixed-ammonium carboxyl amidation (-COO- -> -C(=O)-NH-CH2-CH2-NH3+, +2 e per site)
CATIONIZE_TERMINALS = {
    'ALA': 'ALT', 'ARG': 'ART', 'ASN': 'ANT', 'ASP': 'AST', 'CYS': 'CYT',
    'GLN': 'GNT', 'GLU': 'GLT', 'GLY': 'GYT', 'HIE': 'HET', 'ILE': 'ILT',
    'LEU': 'LET', 'LYS': 'LYT', 'MET': 'MTT', 'PHE': 'PHT', 'PRO': 'PRT',
    'SER': 'SET', 'THR': 'THT', 'TRP': 'TRT', 'TYR': 'TYT', 'VAL': 'VAT',
    'HID': 'HDT', 'HIP': 'HPT', 'CYX': 'CXT', 'CYM': 'CMT',
}
CATIONIZE_REUSED = {'ASC': 'ASL', 'GLC': 'GLS', 'ASX': 'NSL', 'LET': 'LCL'}

# Anionization: amine succinylation (-NH3+ -> -NH-C(=O)-CH2-CH2-COO-, -2 e per site)
ANIONIZE_TERMINALS = {
    'ALA': 'ALZ', 'ARG': 'ARZ', 'ASN': 'ANZ', 'ASP': 'ASZ', 'CYS': 'CYZ',
    'GLN': 'GNZ', 'GLU': 'GLZ', 'GLY': 'GYZ', 'HIE': 'HEZ', 'ILE': 'ILZ',
    'LEU': 'LEZ', 'LYS': 'LYZ', 'MET': 'MTZ', 'PHE': 'PHZ', 'PRO': 'PRZ',
    'SER': 'SEZ', 'THR': 'THZ', 'TRP': 'TRZ', 'TYR': 'TYZ', 'VAL': 'VAZ',
    'HID': 'HDZ', 'HIP': 'HPZ', 'CYX': 'CXZ', 'CYM': 'CMZ',
}
ANIONIZE_LYS_STATES = [
    ('LSU', 'internal', {'side'}),
    ('LSN', 'n_terminal', {'side'}),
    ('LSC', 'c_terminal', {'side'}),
    ('LYZ', 'n_terminal', {'terminal'}),
    ('LSB', 'n_terminal', {'side', 'terminal'}),
]


def _cationize_templates():
    rows = []

    def add(name, parent, context, groups):
        native = SIDE_CHARGE.get(parent, 0) + (
            1 if context == 'n_terminal' else -1 if context == 'c_terminal' else 0
        )
        rows.append(dict(
            name=name, parent=parent, context=context, modified_groups=sorted(groups),
            formal_charge=native + 2 * len(groups),
            source_unit=('N' if context == 'n_terminal' else 'C' if context == 'c_terminal' else '') + parent,
            reused_from=CATIONIZE_REUSED.get(name), disulfide=parent == 'CYX',
        ))

    for parent, name, nterm in [('ASP', 'ASC', 'ASX'), ('GLU', 'GLC', 'GLX')]:
        add(name, parent, 'internal', {'side'})
        add(nterm, parent, 'n_terminal', {'side'})
    for parent, name in CATIONIZE_TERMINALS.items():
        add(name, parent, 'c_terminal', {'terminal'})
    for parent, side, both in [('ASP', 'ASZ', 'ASD'), ('GLU', 'GLZ', 'GLD')]:
        add(side, parent, 'c_terminal', {'side'})
        add(both, parent, 'c_terminal', {'side', 'terminal'})
    return rows


def _anionize_templates():
    rows = []

    def add(name, parent, context, groups):
        native = SIDE_CHARGE.get(parent, 0) + (
            1 if context == 'n_terminal' else -1 if context == 'c_terminal' else 0
        )
        rows.append(dict(
            name=name, parent=parent, context=context, modified_groups=sorted(groups),
            formal_charge=native - 2 * len(groups),
            source_unit=('N' if context == 'n_terminal' else 'C' if context == 'c_terminal' else '') + parent,
            reused_from=None, disulfide=parent == 'CYX',
        ))

    for name, context, groups in ANIONIZE_LYS_STATES:
        add(name, 'LYS', context, groups)
    for parent, name in ANIONIZE_TERMINALS.items():
        if parent != 'LYS':
            add(name, parent, 'n_terminal', {'terminal'})
    return rows


MIXED_TEMPLATES = [
    dict(
        name='ASM', parent='ASP', context='n_terminal',
        modified_groups=['side', 'terminal'],
        side_mode='cationize', terminal_mode='anionize',
        formal_charge=0, source_unit='NASP', reused_from=None, disulfide=False,
    ),
    dict(
        name='GLM', parent='GLU', context='n_terminal',
        modified_groups=['side', 'terminal'],
        side_mode='cationize', terminal_mode='anionize',
        formal_charge=0, source_unit='NGLU', reused_from=None, disulfide=False,
    ),
    dict(
        name='LYM', parent='LYS', context='c_terminal',
        modified_groups=['side', 'terminal'],
        side_mode='anionize', terminal_mode='cationize',
        formal_charge=0, source_unit='CLYS', reused_from=None, disulfide=False,
    ),
]


_BUILTIN_TEMPLATES: dict[str, tuple[dict, ...]] = {
    'cationize': tuple(_cationize_templates()),
    'anionize': tuple(_anionize_templates()),
    'mixed': tuple(MIXED_TEMPLATES),
}
_BUILTIN_BY_NAME: dict[str, dict[str, dict]] = {
    m: {item['name']: item for item in rows}
    for m, rows in _BUILTIN_TEMPLATES.items()
}


def _clone_entry(item: dict) -> dict:
    return dict(item, modified_groups=list(item['modified_groups']))


def _builtin_templates(mode: str = 'cationize'):
    resolved = 'mixed' if (mode or '').strip().lower() == 'mixed' else normalize_mode(mode)
    return [_clone_entry(item) for item in _BUILTIN_TEMPLATES[resolved]]


def is_builtin_template(name: str, mode: str | None = None) -> bool:
    modes = ('cationize', 'anionize', 'mixed') if mode is None else (
        ('mixed',) if (mode or '').strip().lower() == 'mixed' else (normalize_mode(mode),)
    )
    return any(name in _BUILTIN_BY_NAME[m] for m in modes)


def load_library_manifest(folder: str | Path, mode: str) -> dict:
    """Read validated template metadata from a custom parameter directory's manifest.json."""
    resolved_mode = 'mixed' if (mode or '').strip().lower() == 'mixed' else normalize_mode(mode)
    path = Path(folder).resolve()
    manifest_path = path / 'manifest.json'
    if not manifest_path.is_file():
        raise FileNotFoundError(f'Missing manifest.json in parameter library: {path}')
    data = json.loads(manifest_path.read_text(encoding='utf-8'))
    builtin_names = set(_BUILTIN_BY_NAME[resolved_mode])
    lib_custom = bool(data.get('custom_chemistry', False))
    allow_partial_flag = bool(data.get('allow_partial', False))
    rows = []
    seen_names = set()
    for row in data.get('templates', []):
        status = row.get('status')
        if status is not None and status not in _ACCEPTED_STATUSES:
            continue
        name = str(row.get('name', '')).strip()
        if len(name) != 3 or not name.isalnum():
            raise ValueError(f'Invalid custom residue template name in {manifest_path}: {name!r}')
        if name in seen_names:
            raise ValueError(f'Duplicate template name {name!r} in {manifest_path}')
        seen_names.add(name)
        parent = str(row.get('parent', '')).strip()
        context = str(row.get('context', '')).strip()
        groups = sorted(str(g).strip() for g in row.get('modified_groups', []))
        if not parent or context not in {'internal', 'n_terminal', 'c_terminal'} or not groups:
            raise ValueError(f'Incomplete template metadata for {name} in {manifest_path}')
        entry = dict(row)
        entry['name'] = name
        entry['parent'] = parent
        entry['context'] = context
        entry['modified_groups'] = groups
        entry.setdefault('source_unit', ('N' if context == 'n_terminal' else 'C' if context == 'c_terminal' else '') + parent)
        entry.setdefault('reused_from', None)
        entry.setdefault('disulfide', parent == 'CYX')
        entry['custom_chemistry'] = bool(row.get('custom_chemistry', lib_custom or (name not in builtin_names)))
        rows.append(entry)
    if not rows:
        raise ValueError(f'No validated templates found in {manifest_path}')
    return dict(
        mode=resolved_mode,
        folder=path,
        templates=rows,
        by_name={r['name']: r for r in rows},
        allow_partial=allow_partial_flag,
        custom_chemistry=lib_custom or any(r['custom_chemistry'] for r in rows),
    )


@contextmanager
def use_parameter_libraries(
    *,
    cationize: str | Path | None = None,
    anionize: str | Path | None = None,
    mixed: str | Path | None = None,
):
    """Temporarily bind custom manifest-backed catalogs for one or more modes."""
    current = dict(_ACTIVE_OVERRIDES.get() or {})
    for mode_key, folder in (('cationize', cationize), ('anionize', anionize), ('mixed', mixed)):
        if folder is not None:
            path = Path(folder)
            if (path / 'manifest.json').is_file():
                current[mode_key] = load_library_manifest(path, mode_key)
    token = _ACTIVE_OVERRIDES.set(current)
    try:
        yield current
    finally:
        _ACTIVE_OVERRIDES.reset(token)


def allow_partial(mode: str = 'cationize') -> bool:
    resolved = 'mixed' if (mode or '').strip().lower() == 'mixed' else normalize_mode(mode)
    overrides = _ACTIVE_OVERRIDES.get() or {}
    if resolved in overrides:
        return bool(overrides[resolved].get('allow_partial', False))
    return False


def mixed_templates():
    overrides = _ACTIVE_OVERRIDES.get() or {}
    if 'mixed' in overrides:
        return [_clone_entry(item) for item in overrides['mixed']['templates']]
    return [_clone_entry(item) for item in _BUILTIN_TEMPLATES['mixed']]


def templates(mode: str = 'cationize'):
    if (mode or '').strip().lower() == 'mixed':
        return mixed_templates()
    resolved = normalize_mode(mode)
    overrides = _ACTIVE_OVERRIDES.get() or {}
    if resolved in overrides:
        return [_clone_entry(item) for item in overrides[resolved]['templates']]
    return [_clone_entry(item) for item in _BUILTIN_TEMPLATES[resolved]]


def by_name(name: str, mode: str = 'cationize'):
    resolved = 'mixed' if (mode or '').strip().lower() == 'mixed' else normalize_mode(mode)
    overrides = _ACTIVE_OVERRIDES.get() or {}
    table = overrides[resolved]['by_name'] if resolved in overrides else _BUILTIN_BY_NAME[resolved]
    entry = table.get(name)
    if entry is None:
        raise StopIteration(name)
    return _clone_entry(entry)


def resolve(parent: str, context: str, groups, mode: str = 'cationize'):
    matches = [
        item for item in templates(mode)
        if (item['parent'], item['context'], set(item['modified_groups'])) == (parent, context, set(groups))
    ]
    if len(matches) != 1:
        raise ValueError(f'Unsupported {mode} chemical state: {parent} / {context} / {sorted(groups)}')
    return matches[0]


def resolve_optional(parent: str, context: str, groups, mode: str = 'cationize') -> dict | None:
    """Return matching template spec, or None when absent in an allow_partial custom library."""
    matches = [
        item for item in templates(mode)
        if (item['parent'], item['context'], set(item['modified_groups'])) == (parent, context, set(groups))
    ]
    if len(matches) == 1:
        return matches[0]
    if len(matches) == 0 and allow_partial(mode):
        return None
    raise ValueError(
        f'Unsupported {mode} chemical state: {parent} / {context} / {sorted(groups)} '
        '(add this template to manifest.json or set "allow_partial": true to skip unparameterized sites)'
    )


def resolve_mixed(parent: str, context: str):
    """Return the doubly modified bivalent terminal template (ASM, GLM, or LYM)."""
    matches = [
        item for item in mixed_templates()
        if (item['parent'], item['context']) == (parent, context)
    ]
    if len(matches) != 1:
        raise ValueError(f'Unsupported mixed bivalent chemical state: {parent} / {context}')
    return matches[0]


def all_modified_names() -> frozenset[str]:
    overrides = _ACTIVE_OVERRIDES.get() or {}
    names = set()
    for mode in ('cationize', 'anionize', 'mixed'):
        table = overrides[mode]['by_name'] if mode in overrides else _BUILTIN_BY_NAME[mode]
        names.update(table)
    return frozenset(names)


def find_any(name: str) -> list[tuple[str, dict]]:
    overrides = _ACTIVE_OVERRIDES.get() or {}
    matches = []
    for mode in ('cationize', 'anionize', 'mixed'):
        table = overrides[mode]['by_name'] if mode in overrides else _BUILTIN_BY_NAME[mode]
        entry = table.get(name)
        if entry is not None:
            matches.append((mode, _clone_entry(entry)))
    return matches


def resolve_by_name_and_context(
    name: str,
    context: str | None = None,
    preferred_mode: str | None = None,
) -> tuple[str, dict] | None:
    """Resolve a modified residue name across both catalogs, using context to disambiguate ASZ/GLZ."""
    matches = find_any(name)
    if not matches:
        return None
    if len(matches) == 1:
        return matches[0]
    if context is not None:
        by_ctx = [(mode, item) for mode, item in matches if item['context'] == context]
        if len(by_ctx) == 1:
            return by_ctx[0]
        return None
    if preferred_mode is not None:
        normalized = normalize_mode(preferred_mode)
        by_mode = [(mode, item) for mode, item in matches if mode == normalized]
        if len(by_mode) == 1:
            return by_mode[0]
    return None
