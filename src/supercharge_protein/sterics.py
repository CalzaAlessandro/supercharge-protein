"""Deterministic local bond rotations constrained by an explicit covalent graph.

All indices are zero based; coordinates and LJ half-Rmin radii are in Å. This
module ranks a geometric repulsive overlap heuristic, never a physical energy.
The caller declares chemically rotatable bonds and protects the backbone; no
bond orders, aromaticity, or chemical rotatability are guessed from distances.
"""
from __future__ import annotations

from dataclasses import dataclass
import numbers
from typing import Iterable, Sequence

import numpy as np
from scipy.spatial.distance import cdist


@dataclass(frozen=True)
class RotatableBond:
    """Oriented bond: base stays fixed and the tip-side component can rotate."""

    base: int
    tip: int


@dataclass(frozen=True)
class Rotation:
    base: int
    tip: int
    moving_atoms: tuple[int, ...]


def _index(value, atom_count: int) -> int:
    if isinstance(value, bool) or not isinstance(value, numbers.Integral) or not 0 <= value < atom_count:
        raise ValueError(f'Atom index {value!r} outside a graph of {atom_count} atoms')
    return int(value)


def _graph(bonds, atom_count: int):
    graph = [set() for _ in range(atom_count)]
    for bond in bonds:
        if len(bond) != 2:
            raise ValueError('Every bond must contain two atom indices')
        i, j = (_index(value, atom_count) for value in bond)
        if i == j:
            raise ValueError('Self-bonds are invalid')
        graph[i].add(j)
        graph[j].add(i)
    return graph


def derive_rotations(
    bonds: Iterable[tuple[int, int]], rotatable_bonds: Sequence[RotatableBond],
    residue_ids: Sequence[str], *, protected_atoms: Iterable[int] = (),
    disulfide_bonds: Iterable[tuple[int, int]] = (),
) -> tuple[Rotation, ...]:
    """Derive distal components, refusing ring/protected/interresidue movement.

    ``residue_ids`` must uniquely identify complete residues across chains.
    Caller-declared disulfide endpoints may never move. An unlisted disulfide
    connecting different residues is also rejected by the interresidue check.
    Any protected atom in a distal component causes rejection, even if that
    atom lies on the rotation axis. Supply every backbone atom as protected.
    """
    count = len(residue_ids)
    if not count or any(not isinstance(value, str) or not value for value in residue_ids):
        raise ValueError('residue_ids must contain a nonempty ID for every atom')
    graph = _graph(bonds, count)
    protected = {_index(value, count) for value in protected_atoms}
    for pair in disulfide_bonds:
        if len(pair) != 2:
            raise ValueError('Every disulfide bond must have two endpoints')
        i, j = (_index(value, count) for value in pair)
        if j not in graph[i]:
            raise ValueError('Declared disulfide is not present in the bond graph')
        protected.update((i, j))
    axes, seen = [], set()
    for bond in rotatable_bonds:
        if not isinstance(bond, RotatableBond):
            raise ValueError('rotatable_bonds must contain RotatableBond objects')
        base, tip = _index(bond.base, count), _index(bond.tip, count)
        if tip not in graph[base]:
            raise ValueError('Rotatable bond is absent from the covalent graph')
        edge = tuple(sorted((base, tip)))
        if edge in seen:
            raise ValueError('A rotatable bond may only be declared once')
        seen.add(edge)
        distal, stack = {tip}, [tip]
        while stack:
            node = stack.pop()
            for neighbor in graph[node]:
                if {node, neighbor} == {base, tip} or neighbor in distal:
                    continue
                distal.add(neighbor)
                stack.append(neighbor)
        if base in distal:
            raise ValueError('Rotation would move a ring')
        if residue_ids[base] != residue_ids[tip] or any(residue_ids[index] != residue_ids[tip] for index in distal):
            raise ValueError('Rotation would move an interresidue covalent component')
        if distal & protected:
            raise ValueError('Rotation would move a protected atom or disulfide')
        axes.append(Rotation(base, tip, tuple(sorted(distal))))
    if not axes:
        raise ValueError('At least one rotatable bond is required')
    return tuple(axes)


def _arrays(coordinates, lj_radii_A):
    xyz = np.asarray(coordinates, dtype=float)
    radii = np.asarray(lj_radii_A, dtype=float)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or not len(xyz) or not np.isfinite(xyz).all():
        raise ValueError('Coordinates must be a finite nonempty N by 3 array')
    if radii.shape != (len(xyz),) or not np.isfinite(radii).all() or np.any(radii < 0):
        raise ValueError('LJ radii must be finite nonnegative values for every atom')
    return xyz, radii


def _exclusions(graph, moving):
    excluded = np.zeros((len(moving), len(graph)), dtype=bool)
    for row, index in enumerate(moving):
        seen, front = {int(index)}, {int(index)}
        for _ in range(3):
            front = {neighbor for node in front for neighbor in graph[node]} - seen
            seen.update(front)
        excluded[row, list(seen)] = True
    return excluded


def _score(coordinates, moving, threshold, excluded):
    if not len(moving):
        return 0.0
    distances = cdist(coordinates[moving], coordinates)
    with np.errstate(over='ignore', invalid='ignore'):
        ratio = np.maximum(threshold / np.maximum(distances, 0.25), 1.0)
        penalty = ratio**12 - 1.0
        penalty[excluded] = 0.0
        result = float(penalty.sum())
    if not np.isfinite(result):
        raise ValueError('Overlap score overflow; inspect LJ radii and coordinates')
    return result


def overlap_score(coordinates, bonds, lj_radii_A, moving_atoms, *, scale: float = 0.75) -> float:
    """Sum repulsive overlap of moving atoms against the entire supplied system.

    The threshold is ``scale * (LJ radius i + LJ radius j)``. Distances below
    0.25 Å are clamped; self and pairs separated by at most three covalent bonds
    are excluded. Moving-moving interactions are counted from both endpoints,
    preserving the prior deterministic heuristic. This is not a force-field
    energy and does not test torsional preferences or electrostatic suitability.
    """
    xyz, radii = _arrays(coordinates, lj_radii_A)
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError('scale must be finite and positive')
    graph = _graph(bonds, len(xyz))
    moving = np.array(sorted({_index(value, len(xyz)) for value in moving_atoms}), dtype=int)
    threshold = scale * (radii[moving, None] + radii[None, :])
    return _score(xyz, moving, threshold, _exclusions(graph, moving))


def _quantized(score: float) -> float:
    """Nine significant digits: rotamers related by symmetry tie despite platform rounding noise."""
    return float(f'{score:.9g}')


def _rotate(coordinates, rotation: Rotation, angle: int):
    if angle == 0:
        return coordinates.copy()
    axis = coordinates[rotation.tip] - coordinates[rotation.base]
    length = np.linalg.norm(axis)
    if not np.isfinite(length) or length <= 1e-12:
        raise ValueError('A rotatable bond has a degenerate geometric axis')
    axis = axis / length
    moving = np.array(rotation.moving_atoms, dtype=int)
    vectors = coordinates[moving] - coordinates[rotation.base]
    theta = np.deg2rad(angle)
    result = coordinates.copy()
    result[moving] = (coordinates[rotation.base] + vectors * np.cos(theta)
                      + np.cross(axis, vectors) * np.sin(theta)
                      + np.outer(vectors @ axis, axis) * (1 - np.cos(theta)))
    # Axis endpoints are mathematically invariant; retain exact supplied values.
    result[rotation.tip] = coordinates[rotation.tip]
    return result


def choose_rotamer(
    coordinates, bonds, lj_radii_A, rotatable_bonds: Sequence[RotatableBond], *,
    residue_ids: Sequence[str], protected_atoms: Iterable[int] = (),
    disulfide_bonds: Iterable[tuple[int, int]] = (), beam_width: int = 8,
    scale: float = 0.75,
):
    """Return copied coordinates and a deterministic 60° beam-search report.

    The explicit bond order determines the sequence of rotations. Stable angle
    tuple ordering resolves tied scores; scores are compared to nine significant
    digits so that symmetry-equivalent rotamers tie on every platform. Every covalent length is verified and
    protected coordinates remain unchanged. The original pose is retained when
    necessary to guarantee a nonincreasing score. Perform physical minimization
    separately; a low geometric overlap score is not structural validation.
    """
    xyz, radii = _arrays(coordinates, lj_radii_A)
    if len(residue_ids) != len(xyz):
        raise ValueError('residue_ids must identify every coordinate')
    if isinstance(beam_width, bool) or not isinstance(beam_width, numbers.Integral) or beam_width < 1:
        raise ValueError('beam_width must be a positive integer')
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError('scale must be finite and positive')
    bonds = tuple(tuple(bond) for bond in bonds)
    protected = tuple(protected_atoms)
    disulfides = tuple(tuple(pair) for pair in disulfide_bonds)
    axes = derive_rotations(bonds, rotatable_bonds, residue_ids,
                            protected_atoms=protected, disulfide_bonds=disulfides)
    graph = _graph(bonds, len(xyz))
    moving = np.array(sorted({index for axis in axes for index in axis.moving_atoms}), dtype=int)
    for rotation in axes:
        if np.linalg.norm(xyz[rotation.tip] - xyz[rotation.base]) <= 1e-12:
            raise ValueError('A rotatable bond has a degenerate geometric axis')
    moving_set = set(moving.tolist())
    if len(axes) and len(moving) and len(xyz) > 256:
        anchor = xyz[axes[0].base]
        fixed_bases = {ax.base for ax in axes if ax.base not in moving_set} or {axes[0].base}
        sub_nodes = moving_set | fixed_bases
        sub_bond_sum = sum(
            float(np.linalg.norm(xyz[u] - xyz[v]))
            for u, v in bonds
            if u in sub_nodes and v in sub_nodes and (u in moving_set or v in moving_set)
        )
        base_span = max(float(np.linalg.norm(xyz[b] - anchor)) for b in fixed_bases)
        r_move = float(np.max(np.linalg.norm(xyz[moving] - anchor, axis=1)))
        max_thresh = float(scale * (float(np.max(radii[moving])) + float(np.max(radii))))
        cutoff = max(r_move, base_span + sub_bond_sum) + max_thresh + 1.0
        dists = np.linalg.norm(xyz - anchor, axis=1)
        must_keep = moving_set | {ax.base for ax in axes} | {ax.tip for ax in axes}
        local_mask = dists <= cutoff
        for idx in must_keep:
            local_mask[idx] = True
        active = np.flatnonzero(local_mask)
        remap = {int(old): new for new, old in enumerate(active)}
        local_xyz = xyz[active]
        local_radii = radii[active]
        local_moving = np.array([remap[int(i)] for i in moving], dtype=int)
        local_axes = tuple(
            Rotation(remap[ax.base], remap[ax.tip], tuple(remap[int(i)] for i in ax.moving_atoms))
            for ax in axes
        )
        local_excluded = np.zeros((len(moving), len(active)), dtype=bool)
        for row, index in enumerate(moving):
            seen, front = {int(index)}, {int(index)}
            for _ in range(3):
                front = {neighbor for node in front for neighbor in graph[node]} - seen
                seen.update(front)
            local_hits = [remap[n] for n in seen if n in remap]
            if local_hits:
                local_excluded[row, local_hits] = True
        local_threshold = scale * (local_radii[local_moving, None] + local_radii[None, :])
        initial = _score(local_xyz, local_moving, local_threshold, local_excluded)
        beam = [(initial, (), local_xyz.copy())]
        for rotation in local_axes:
            candidates = []
            for score, angles, old in beam:
                candidates.append((score, angles + (0,), old))
                for angle in (60, 120, 180, 240, 300):
                    new = _rotate(old, rotation, angle)
                    candidates.append((_score(new, local_moving, local_threshold, local_excluded), angles + (angle,), new))
            beam = sorted(candidates, key=lambda item: (_quantized(item[0]), item[1]))[:beam_width]
        final, angles, best_local = min(beam, key=lambda item: (_quantized(item[0]), item[1]))
        result = xyz.copy()
        if _quantized(final) > _quantized(initial):
            final, angles = initial, (0,) * len(axes)
        else:
            result[active] = best_local
    else:
        excluded = _exclusions(graph, moving)
        threshold = scale * (radii[moving, None] + radii[None, :])
        initial = _score(xyz, moving, threshold, excluded)
        beam = [(initial, (), xyz.copy())]
        for rotation in axes:
            candidates = []
            for score, angles, old in beam:
                candidates.append((score, angles + (0,), old))
                for angle in (60, 120, 180, 240, 300):
                    new = _rotate(old, rotation, angle)
                    candidates.append((_score(new, moving, threshold, excluded), angles + (angle,), new))
            beam = sorted(candidates, key=lambda item: (_quantized(item[0]), item[1]))[:beam_width]
        final, angles, result = min(beam, key=lambda item: (_quantized(item[0]), item[1]))
        if _quantized(final) > _quantized(initial):
            final, angles, result = initial, (0,) * len(axes), xyz.copy()
    if bonds:
        moving_bonds = [bond for bond in bonds if bond[0] in moving_set or bond[1] in moving_set]
        if moving_bonds:
            edges = np.asarray(moving_bonds, dtype=int)
            d_new = np.linalg.norm(result[edges[:, 0]] - result[edges[:, 1]], axis=1)
            d_old = np.linalg.norm(xyz[edges[:, 0]] - xyz[edges[:, 1]], axis=1)
            if not np.allclose(d_new, d_old, rtol=1e-10, atol=1e-8):
                raise RuntimeError('A rotation changed a covalent bond length')
    fixed = set(protected) | {index for pair in disulfides for index in pair}
    if fixed and not np.array_equal(result[sorted(fixed)], xyz[sorted(fixed)]):
        raise RuntimeError('A rotation moved protected atoms')
    report = dict(
        initial_steric_score=initial, final_steric_score=final,
        rotatable_bonds=[[rotation.base, rotation.tip] for rotation in axes],
        rotations_degrees=list(angles), moving_atoms=moving.tolist(),
        maximum_displacement_A=float(np.max(np.linalg.norm(result - xyz, axis=1))),
        criterion='Geometric overlap using 0.75 times LJ half-Rmin sums by default; excludes pairs within three covalent bonds; not a physical energy',
        overlap_scale=float(scale), beam_width=int(beam_width),
    )
    return result, report
