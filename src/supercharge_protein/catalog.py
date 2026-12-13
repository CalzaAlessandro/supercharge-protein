"""Complete, explicit chemical-state catalogs for cationization and anionization."""
from __future__ import annotations

from .modes import normalize_mode

SIDE_CHARGE = {'ARG': 1, 'LYS': 1, 'HIP': 1, 'ASP': -1, 'GLU': -1, 'CYM': -1}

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


def mixed_templates():
    return [dict(item, modified_groups=list(item['modified_groups'])) for item in MIXED_TEMPLATES]


def templates(mode: str = 'cationize'):
    if (mode or '').strip().lower() == 'mixed':
        return mixed_templates()
    mode = normalize_mode(mode)
    return _cationize_templates() if mode == 'cationize' else _anionize_templates()


def by_name(name: str, mode: str = 'cationize'):
    return next(item for item in templates(mode) if item['name'] == name)


def resolve(parent: str, context: str, groups, mode: str = 'cationize'):
    matches = [
        item for item in templates(mode)
        if (item['parent'], item['context'], set(item['modified_groups'])) == (parent, context, set(groups))
    ]
    if len(matches) != 1:
        raise ValueError(f'Unsupported {mode} chemical state: {parent} / {context} / {sorted(groups)}')
    return matches[0]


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
    return frozenset(
        item['name']
        for mode in ('cationize', 'anionize', 'mixed')
        for item in templates(mode)
    )


def find_any(name: str) -> list[tuple[str, dict]]:
    matches = []
    for mode in ('cationize', 'anionize', 'mixed'):
        for item in templates(mode):
            if item['name'] == name:
                matches.append((mode, item))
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
