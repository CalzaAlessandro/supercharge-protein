"""Single source of truth for supported chemical supercharging modes."""
from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path

VALID_MODES = ('cationize', 'anionize')


@dataclass(frozen=True)
class ModeSpec:
    name: str
    noun: str
    verb: str
    group_noun: str
    parameters_subdir: str
    xml_name: str
    frcmod_name: str
    custom_atom_type: str
    default_probe_radius: float
    fixed_group_key: str
    fixed_group_label: str
    fixed_group_charge: int
    charge_change: int
    uses_electrostatics: bool
    default_ranking_rule: str
    type_prefix: str


SPECS = {
    'cationize': ModeSpec(
        name='cationize',
        noun='cationization',
        verb='amidate',
        group_noun='carboxyl',
        parameters_subdir='cationize',
        xml_name='cationized_residues.xml',
        frcmod_name='cationize_torsions.frcmod',
        custom_atom_type='JC',
        default_probe_radius=1.369,
        fixed_group_key='introduced_amines',
        fixed_group_label='introduced ammonium groups',
        fixed_group_charge=1,
        charge_change=2,
        uses_electrostatics=True,
        default_ranking_rule='boltzmann-volume-v1',
        type_prefix='cation',
    ),
    'anionize': ModeSpec(
        name='anionize',
        noun='anionization',
        verb='succinylate',
        group_noun='amine',
        parameters_subdir='anionize',
        xml_name='anionized_residues.xml',
        frcmod_name='anionize_torsions.frcmod',
        custom_atom_type='ZC',
        default_probe_radius=1.4,
        fixed_group_key='introduced_carboxylates',
        fixed_group_label='introduced succinyl carboxylates',
        fixed_group_charge=-1,
        charge_change=-2,
        uses_electrostatics=False,
        default_ranking_rule='accessible-volume-v1',
        type_prefix='anion',
    ),
}


def normalize_mode(mode: str | None) -> str:
    value = (mode or 'cationize').strip().lower()
    if value not in SPECS:
        raise ValueError(f'Unsupported supercharging mode {mode!r}; expected one of: {", ".join(VALID_MODES)}')
    return value


def mode_spec(mode: str | None) -> ModeSpec:
    return SPECS[normalize_mode(mode)]


def infer_mode_from_library(library: str | Path | None, default: str = 'cationize') -> str:
    """Infer 'cationize' vs 'anionize' from a residue library directory or manifest."""
    if library is None:
        return normalize_mode(default)
    path = Path(library)
    manifest_path = path / 'manifest.json'
    if manifest_path.is_file():
        try:
            data = json.loads(manifest_path.read_text(encoding='utf-8'))
            declared = str(data.get('mode', '') or '').strip().lower()
            if declared in SPECS:
                return declared
            names = {row.get('name') for row in data.get('templates', [])}
            if 'LSU' in names or 'ALZ' in names or 'LSB' in names:
                return 'anionize'
            if 'ASC' in names or 'GLC' in names or 'LET' in names:
                return 'cationize'
        except (OSError, ValueError):
            pass
    if (path / 'anionize_torsions.frcmod').is_file() or (path / 'LSU.lib').is_file():
        return 'anionize'
    if (path / 'cationize_torsions.frcmod').is_file() or (path / 'ASC.lib').is_file():
        return 'cationize'
    if path.name in SPECS:
        return path.name
    return normalize_mode(default)
