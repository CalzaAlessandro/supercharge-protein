"""Orientation-independent site ranking and custom --site-order resolution.

Supports both modes:
- ``cationize`` (``accessible-boltzmann-v1``): Boltzmann-weighted accessible
  volume of a unit positive probe around each carboxyl group, in kBT.
- ``anionize`` (``accessible-volume-v1``): minus the natural logarithm of the
  solvent-accessible volume around each free amine nitrogen.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
import io
import math
from pathlib import Path
import re

import numpy as np
from scipy.spatial import cKDTree
from scipy.special import logsumexp

from . import catalog
from .electrostatics import CandidateGrid
from .modes import mode_spec, normalize_mode

SITE_RULES = {
    'cationize': 'accessible-boltzmann-v1',
    'anionize': 'accessible-volume-v1',
}
SITE_RULE = SITE_RULES['cationize']
TOLERANCE = 1e-6
TOLERANCE_KBT = TOLERANCE
WINDOW_A = 0.25


@dataclass(frozen=True)
class SiteSamples(CandidateGrid):
    """Sample points of all groups; ``weights`` are the accessibility of each point."""

    weights: np.ndarray


@dataclass(frozen=True)
class SiteRank:
    candidate_id: str
    score: float
    accessible_volume_A3: float
    accessible_points: int

    @property
    def score_kBT(self) -> float:
        return self.score


def _smooth(x, half):
    """0 for x <= -half, 1 for x >= half, cubic in between."""
    t = np.clip((np.asarray(x) + half) / (2 * half), 0.0, 1.0)
    return t * t * (3 - 2 * t)


def _positive(value, name):
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f'{name} must be finite and positive')


def _apply_solvent_mask(points, weight, tree, reach, contact, window_A):
    pairs = cKDTree(points).sparse_distance_matrix(tree, reach, output_type='ndarray')
    delta = pairs['v'] - contact[pairs['j']]
    close = delta < window_A
    if np.any(close):
        pi = pairs['i'][close]
        factor = _smooth(delta[close], window_A)
        blocked = np.bincount(pi[factor == 0], minlength=len(points)) > 0
        live = factor > 0
        log_factor = np.bincount(pi[live], weights=np.log(factor[live]), minlength=len(points))
        weight = np.where(blocked, 0.0, weight * np.exp(log_factor))
    keep = weight > 0
    return points[keep], weight[keep]


def sample_sites(coordinates, lj_radii_A, groups, probe_radius_A, *, spacing_A=1.0,
                 sphere_radius_A=5.0, window_A=WINDOW_A, tree=None, mode='cationize'):
    """Sample every group on a lattice fixed to its own local frame."""
    resolved_mode = normalize_mode(mode)
    xyz = np.asarray(coordinates, float)
    radii = np.asarray(lj_radii_A, float)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or not np.isfinite(xyz).all() or radii.shape != (len(xyz),):
        raise ValueError('coordinates must be a finite N by 3 array with one radius per atom')
    if np.any(radii < 0) or not np.isfinite(radii).all() or not math.isfinite(probe_radius_A) or probe_radius_A < 0:
        raise ValueError('radii and probe radius must be finite and nonnegative')
    for value, name in ((spacing_A, 'spacing'), (sphere_radius_A, 'sphere radius'), (window_A, 'window')):
        _positive(value, name)
    contact = radii + probe_radius_A
    tree = cKDTree(xyz) if tree is None else tree
    reach = float(contact.max()) + window_A if len(contact) else window_A
    pieces, weights, indices, offset = [], [], {}, 0

    if resolved_mode == 'cationize':
        base_cache = {}
        for candidate_id, (carbon, first, second) in groups.items():
            mid = (xyz[first] + xyz[second]) / 2
            axis = mid - xyz[carbon]
            axis_norm = float(np.linalg.norm(axis))
            if not math.isfinite(axis_norm) or axis_norm <= 1e-12:
                raise ValueError(f'Degenerate carboxyl geometry for {candidate_id}')
            axis = axis / axis_norm
            side = xyz[first] - xyz[second]
            side = side - axis * (side @ axis)
            side_norm = float(np.linalg.norm(side))
            if not math.isfinite(side_norm) or side_norm <= 1e-12:
                raise ValueError(f'Degenerate carboxyl geometry for {candidate_id}')
            side = side / side_norm
            frame = np.array([axis, side, np.cross(axis, side)])
            extent = sphere_radius_A + window_A + max(np.linalg.norm(xyz[first] - mid), np.linalg.norm(xyz[second] - mid))
            n = int(math.ceil(extent / spacing_A))
            if (2 * n + 1) ** 3 > 50_000_000:
                raise ValueError('Candidate sphere exceeds the sample limit')
            base = base_cache.get(n)
            if base is None:
                axes = np.arange(-n, n + 1) * spacing_A
                base = np.stack(np.meshgrid(axes, axes, axes, indexing='ij'), axis=-1).reshape(-1, 3)
                base_cache[n] = base
            points = mid + base @ frame
            edge = np.minimum(np.linalg.norm(points - xyz[first], axis=1), np.linalg.norm(points - xyz[second], axis=1))
            weight = _smooth(sphere_radius_A - edge, window_A)
            keep = weight > 0
            points, weight = points[keep], weight[keep]
            kept_points, kept_weight = _apply_solvent_mask(points, weight, tree, reach, contact, window_A)
            pieces.append(kept_points)
            weights.append(kept_weight)
            count = len(kept_points)
            indices[candidate_id] = np.arange(offset, offset + count)
            offset += count
    else:
        extent = sphere_radius_A + window_A
        n = int(math.ceil(extent / spacing_A))
        if (2 * n + 1) ** 3 > 50_000_000:
            raise ValueError('Candidate sphere exceeds the sample limit')
        axes = np.arange(-n, n + 1) * spacing_A
        base = np.stack(np.meshgrid(axes, axes, axes, indexing='ij'), axis=-1).reshape(-1, 3)
        base_weight = _smooth(sphere_radius_A - np.linalg.norm(base, axis=1), window_A)
        sphere_keep = base_weight > 0
        base = base[sphere_keep]
        base_weight = base_weight[sphere_keep]
        for candidate_id, (anchor, nitrogen, plane) in groups.items():
            center = xyz[nitrogen]
            axis = center - xyz[anchor]
            axis_norm = float(np.linalg.norm(axis))
            if not math.isfinite(axis_norm) or axis_norm <= 1e-12:
                raise ValueError(f'Degenerate amine geometry for {candidate_id}')
            axis = axis / axis_norm
            side = xyz[plane] - xyz[anchor]
            side = side - axis * (side @ axis)
            side_norm = float(np.linalg.norm(side))
            if not math.isfinite(side_norm) or side_norm <= 1e-12:
                raise ValueError(f'Degenerate amine geometry for {candidate_id}')
            side = side / side_norm
            frame = np.array([axis, side, np.cross(axis, side)])
            points = center + base @ frame
            kept_points, kept_weight = _apply_solvent_mask(points, base_weight, tree, reach, contact, window_A)
            pieces.append(kept_points)
            weights.append(kept_weight)
            count = len(kept_points)
            indices[candidate_id] = np.arange(offset, offset + count)
            offset += count

    points = np.concatenate(pieces) if pieces else np.empty((0, 3))
    weight = np.concatenate(weights) if weights else np.empty(0)
    return SiteSamples(points, indices, np.zeros(len(points), dtype=bool), weight)


def rank_potential_sites(potentials, samples, *, spacing_A=1.0):
    """Return ``(rows, unavailable)`` for Boltzmann-weighted electrostatic ranking."""
    phi = np.asarray(potentials, float)
    if phi.shape != (len(samples.points),) or not np.isfinite(phi).all():
        raise ValueError('potentials must be a finite vector with one value per sample point')
    rows, unavailable = [], []
    for candidate_id, index in samples.indices.items():
        if not len(index):
            unavailable.append(candidate_id)
            continue
        weight = samples.weights[index]
        volume = float(weight.sum()) * spacing_A ** 3
        score = -(logsumexp(-phi[index], b=weight) + 3 * math.log(spacing_A))
        rows.append(SiteRank(candidate_id, float(score), volume, int(len(index))))
    return rows, sorted(unavailable)


def rank_accessible_sites(samples, *, spacing_A=1.0):
    """Return ``(rows, unavailable)`` for accessibility-only ranking."""
    rows, unavailable = [], []
    for candidate_id, index in samples.indices.items():
        if not len(index):
            unavailable.append(candidate_id)
            continue
        volume = float(samples.weights[index].sum()) * spacing_A ** 3
        rows.append(SiteRank(candidate_id, -math.log(volume), volume, int(len(index))))
    return rows, sorted(unavailable)


def rank_sites(first_arg, second_arg=None, *, spacing_A=1.0):
    """Compatibility wrapper accepting ``(potentials, samples)`` or ``(samples,)``."""
    if second_arg is None and isinstance(first_arg, SiteSamples):
        return rank_accessible_sites(first_arg, spacing_A=spacing_A)
    return rank_potential_sites(first_arg, second_arg, spacing_A=spacing_A)


def site_key(candidate):
    return candidate.residue_ordinal, candidate.group


def order_sites(rows, candidates, tolerance=TOLERANCE):
    """Order by score; sites within ``tolerance`` of the best go by residue ordinal and group."""
    if not rows:
        return [], []
    keys = {candidate.candidate_id: site_key(candidate) for candidate in candidates}
    ordered = sorted(rows, key=lambda row: (row.score, keys[row.candidate_id]))
    tied = sorted((row for row in ordered if row.score <= ordered[0].score + tolerance),
                  key=lambda row: keys[row.candidate_id])
    winner = tied[0]
    ordered = [winner] + [row for row in ordered if row is not winner]
    return ordered, [row.candidate_id for row in tied]


SITE_ORDER_COLUMNS_BY_MODE = {
    'cationize': ('step', 'candidate_id', 'chain', 'residue', 'residue_name', 'group',
                  'score_kBT', 'gap_to_next_kBT', 'tied_sites', 'replayed'),
    'anionize': ('step', 'candidate_id', 'chain', 'residue', 'residue_name', 'group',
                 'score', 'gap_to_next', 'tied_sites', 'replayed'),
}
SITE_ORDER_COLUMNS = SITE_ORDER_COLUMNS_BY_MODE['cationize']


def render_site_order(records, *, mode='cationize', renumber=False):
    """CSV text for committed steps; ``records`` are the per-step ``selection`` dictionaries."""
    resolved_mode = normalize_mode(mode)
    columns = SITE_ORDER_COLUMNS_BY_MODE[resolved_mode]
    score_col, gap_col = columns[6], columns[7]
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator='\n')
    writer.writerow((*columns, 'global_step') if renumber else columns)
    for local_step, record in enumerate(records, 1):
        score = record.get(score_col, record.get('score'))
        gap = record.get(gap_col, record.get('gap_to_next'))
        row = [
            local_step if renumber else record['step'],
            record['candidate_id'], record['chain'], record['residue'],
            record['residue_name'], record['group'],
            '' if score is None else f"{score:.6f}",
            '' if gap is None else f"{gap:.6f}",
            '' if record['tied_sites'] is None else record['tied_sites'],
            'yes' if record['replayed'] else 'no',
        ]
        if renumber:
            row.append(record['step'])
        writer.writerow(row)
    return buffer.getvalue()


_CANONICAL_ID_RE = re.compile(r'^r\d+:chain=.*:pdb=.*:group=(side|terminal)$')
_PDB_NUM_RE = re.compile(r'^-?\d+[A-Za-z]?$')
_RESIDUE_TOKEN_RE = re.compile(r'^(?:([A-Za-z]{3}))?(-?\d+[A-Za-z]?)$')
_GROUPS = frozenset(('side', 'terminal'))
_KNOWN_RESNAMES = frozenset((
    'ALA', 'ARG', 'ASN', 'ASP', 'ASH', 'CYS', 'CYX', 'GLN', 'GLU', 'GLH',
    'GLY', 'HIS', 'HID', 'HIE', 'HIP', 'ILE', 'LEU', 'LYS', 'LYN', 'MET',
    'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'TYM', 'VAL',
))


def _format_site_spec(chain, resname, pdb_id, group):
    res = f'{resname}{pdb_id}' if resname else pdb_id
    parts = ([chain] if chain else []) + [res] + ([group] if group else [])
    return ':'.join(parts)


def _parse_residue_token(token, context):
    match = _RESIDUE_TOKEN_RE.match(token)
    if not match:
        raise ValueError(f'{context}: invalid residue identifier {token!r}')
    resname, pdb_id = match.groups()
    if resname is not None:
        resname = resname.upper()
    return resname, pdb_id


def _parse_human_tokens(tokens, context):
    if len(tokens) == 1:
        resname, pdb_id = _parse_residue_token(tokens[0], context)
        return None, resname, pdb_id, None
    if len(tokens) == 2:
        if tokens[1].lower() in _GROUPS:
            resname, pdb_id = _parse_residue_token(tokens[0], context)
            return None, resname, pdb_id, tokens[1].lower()
        if tokens[0].upper() in _KNOWN_RESNAMES and _PDB_NUM_RE.match(tokens[1]):
            return None, tokens[0].upper(), tokens[1], None
        resname, pdb_id = _parse_residue_token(tokens[1], context)
        return tokens[0], resname, pdb_id, None
    if len(tokens) == 3:
        if tokens[2].lower() in _GROUPS:
            if tokens[0].upper() in _KNOWN_RESNAMES and _PDB_NUM_RE.match(tokens[1]):
                return None, tokens[0].upper(), tokens[1], tokens[2].lower()
            resname, pdb_id = _parse_residue_token(tokens[1], context)
            return tokens[0], resname, pdb_id, tokens[2].lower()
        if tokens[1].upper() in _KNOWN_RESNAMES and _PDB_NUM_RE.match(tokens[2]):
            return tokens[0], tokens[1].upper(), tokens[2], None
        raise ValueError(f'{context}: expected CHAIN:RESIDUE[:side|terminal], got {":".join(tokens)!r}')
    if len(tokens) == 4 and tokens[1].upper() in _KNOWN_RESNAMES and _PDB_NUM_RE.match(tokens[2]) and tokens[3].lower() in _GROUPS:
        return tokens[0], tokens[1].upper(), tokens[2], tokens[3].lower()
    raise ValueError(f'{context}: invalid site specification {" ".join(tokens)!r}')


def _parse_human_spec(spec, context):
    if ':' in spec:
        tokens = [part.strip() for part in spec.split(':')]
        if any(not part for part in tokens):
            raise ValueError(f'{context}: empty field in site specification {spec!r}')
    else:
        tokens = spec.split()
    return _parse_human_tokens(tokens, context)


def _check_steps(values):
    try:
        steps = [int(value) for value in values]
    except ValueError as exc:
        raise ValueError('Site order steps must be integers') from exc
    if steps != list(range(1, len(steps) + 1)):
        raise ValueError('Site order steps must be consecutive from 1')


def _strip_unquoted_comment(line: str) -> str:
    """Strip an unquoted '#' comment while preserving '#' inside double-quoted CSV fields."""
    in_quotes = False
    i = 0
    length = len(line)
    while i < length:
        ch = line[i]
        if ch == '"':
            if in_quotes and i + 1 < length and line[i + 1] == '"':
                i += 2
                continue
            in_quotes = not in_quotes
        elif ch == '#' and not in_quotes:
            return line[:i].strip()
        i += 1
    return line.strip()


def read_site_order(path):
    """Read a site order from ``SITE_ORDER.csv``, a custom CSV, or a plain-text list."""
    file_path = Path(path)
    raw_text = file_path.read_text(encoding='utf-8-sig')
    content_lines = []
    for line_no, raw in enumerate(raw_text.splitlines(), 1):
        stripped = _strip_unquoted_comment(raw)
        if stripped:
            content_lines.append((line_no, stripped))
    if not content_lines:
        if file_path.suffix.lower() == '.csv':
            raise ValueError('A site order file needs the columns step and candidate_id, or a residue column')
        raise ValueError('Site order file contains no sites')
    first_line = content_lines[0][1]
    is_csv = file_path.suffix.lower() == '.csv' or ',' in first_line
    if is_csv:
        csv_text = '\n'.join(line for _, line in content_lines) + '\n'
        reader = csv.DictReader(io.StringIO(csv_text))
        raw_fields = reader.fieldnames or []
        fields = [name.strip().lower() for name in raw_fields]
        field_set = set(fields)
        rows = [
            {key.strip().lower(): (value or '').strip() for key, value in row.items() if key is not None}
            for row in reader
        ]
        if 'candidate_id' in field_set:
            if 'step' not in field_set:
                raise ValueError('A site order file needs the columns step and candidate_id')
            _check_steps([row['step'] for row in rows])
            ids = [row['candidate_id'] for row in rows]
            if len(set(ids)) != len(ids) or not all(ids):
                raise ValueError('Site order identifiers must be nonempty and unique')
            return ids
        if 'residue' not in field_set:
            raise ValueError('A site order CSV needs either (step, candidate_id) or a residue column (e.g. chain,residue,group)')
        if not rows:
            raise ValueError('Site order file contains no sites')
        if 'step' in field_set:
            _check_steps([row['step'] for row in rows])
        specs = []
        for idx, row in enumerate(rows, 1):
            context = f'Site order row {idx}'
            residue = row.get('residue', '')
            if not residue:
                raise ValueError(f'{context}: missing residue identifier')
            chain = row.get('chain', '') or None
            group = row.get('group', '').lower() or None
            if group is not None and group not in _GROUPS:
                raise ValueError(f'{context}: group must be side or terminal, got {group!r}')
            resname, pdb_id = _parse_residue_token(residue, context)
            col_resname = row.get('residue_name', '').upper()
            if col_resname:
                if resname and resname != col_resname:
                    raise ValueError(f'{context}: residue_name {col_resname!r} conflicts with {residue!r}')
                resname = col_resname
            specs.append(_format_site_spec(chain, resname, pdb_id, group))
        if len(set(specs)) != len(specs):
            raise ValueError('Site order entries must be unique')
        return specs

    specs = []
    for line_no, text in content_lines:
        context = f'Site order line {line_no}'
        if ',' in text:
            raise ValueError(f'{context}: unexpected comma in plain-text site order (add a CSV header such as chain,residue,group)')
        if _CANONICAL_ID_RE.match(text):
            specs.append(text)
            continue
        chain, resname, pdb_id, group = _parse_human_spec(text, context)
        specs.append(_format_site_spec(chain, resname, pdb_id, group))
    if len(set(specs)) != len(specs):
        raise ValueError('Site order entries must be unique')
    return specs


def resolve_site_order(entries, topology, *, mode=None):
    """Resolve user-supplied site specifications against ``topology`` into canonical ``candidate_id``s."""
    resolved_mode = normalize_mode(mode if mode is not None else getattr(topology, 'mode', 'cationize'))
    noun = mode_spec(resolved_mode).group_noun
    noun_plural = 'carboxyl groups' if noun == 'carboxyl' else 'amines'
    by_id = {candidate.candidate_id: candidate for candidate in topology.candidates}
    residues_by_ordinal = {residue.ordinal: residue for residue in topology.residues}
    resolved = []
    seen = {}
    for step, entry in enumerate(entries, 1):
        if entry in by_id:
            cid = entry
        elif _CANONICAL_ID_RE.match(entry):
            raise ValueError(f'Site order step {step}: {entry} is not an unmodified {noun} of the structure')
        else:
            try:
                chain, resname, pdb_id, group = _parse_human_spec(entry, f'Site order step {step}')
            except ValueError as exc:
                raise ValueError(f'Site order step {step}: {entry!r} is not an unmodified {noun} of the structure') from exc
            pdb_upper = pdb_id.upper()
            matches = []
            for candidate in topology.candidates:
                residue = residues_by_ordinal[candidate.residue_ordinal]
                res_id = residue.original_id if residue.original_id is not None else str(residue.ordinal)
                if res_id.upper() != pdb_upper:
                    continue
                if chain is not None and residue.chain_id != chain:
                    continue
                if group is not None and candidate.group != group:
                    continue
                matches.append((candidate, residue))
            if not matches:
                res_hits = [
                    r for r in topology.residues
                    if (r.original_id if r.original_id is not None else str(r.ordinal)).upper() == pdb_upper
                    and (chain is None or r.chain_id == chain)
                ]
                if res_hits:
                    labels = ', '.join(f'{r.chain_id}:{r.original_id or r.ordinal} ({r.canonical_name})' for r in res_hits)
                    raise ValueError(
                        f'Site order step {step}: {entry!r} matches {labels}, which has no unmodified {noun}'
                        + (f' for group {group!r}' if group else '')
                    )
                raise ValueError(f'Site order step {step}: {entry!r} does not match any unmodified {noun} of the structure')
            if len(matches) > 1:
                ordinals = {r.ordinal for _, r in matches}
                if len(ordinals) == 1:
                    r = matches[0][1]
                    raise ValueError(
                        f'Site order step {step}: {entry!r} is ambiguous on {r.chain_id}:{r.original_id or r.ordinal} '
                        f'(both side and terminal {noun_plural} are unmodified); specify :side or :terminal'
                    )
                chains = ', '.join(sorted({r.chain_id for _, r in matches}))
                raise ValueError(
                    f'Site order step {step}: {entry!r} matches multiple chains ({chains}); specify the chain (e.g. {matches[0][1].chain_id}:{pdb_id})'
                )
            candidate, residue = matches[0]
            if resname is not None:
                allowed = {residue.input_name.upper(), residue.canonical_name.upper(), residue.parent.upper()}
                if resname not in allowed:
                    parent = next((t['parent'].upper() for t in catalog.templates(resolved_mode) if t['name'].upper() == resname), None)
                    if parent != residue.parent.upper():
                        raise ValueError(
                            f'Site order step {step}: {entry!r} specifies {resname}, but '
                            f'{residue.chain_id}:{residue.original_id or residue.ordinal} is {residue.canonical_name}'
                        )
            cid = candidate.candidate_id
        if cid in seen:
            raise ValueError(f'Site order step {step}: {entry!r} duplicates site {cid} from step {seen[cid]}')
        seen[cid] = step
        resolved.append(cid)
    return resolved
