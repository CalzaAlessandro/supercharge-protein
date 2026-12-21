"""Read Amber OFF units needed for model construction, without copying the library."""
from functools import lru_cache
import os
import re
import shlex


_FALLBACK_ELEMENTS = {
    'CL': 17, 'BR': 35,
    'H': 1, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'P': 15, 'S': 16, 'I': 53,
}


@lru_cache(maxsize=256)
def _parse(path, mtime_ns, size):
    """Parse one OFF file; the file stamp in the key invalidates edited libraries."""
    sections, current = {}, None
    with open(path, encoding='utf-8') as handle:
        for line in handle.read().splitlines():
            header = re.match(r'^!entry\.([^.]+)\.unit\.([^ ]+)', line)
            if header:
                current = (header[1], header[2])
                sections[current] = []
            elif line.startswith('!'):
                current = None
            elif current and line.strip():
                sections[current].append(shlex.split(line))
    units = {}
    for name, section in sections:
        if section != 'atoms':
            continue
        atoms = []
        for row in sections[name, 'atoms']:
            z = int(row[6])
            if z <= 0:
                stripped = row[0].lstrip('0123456789').upper()
                z = _FALLBACK_ELEMENTS.get(stripped[:2], _FALLBACK_ELEMENTS.get(stripped[:1]))
                if z is None:
                    raise ValueError(f'{path}: cannot infer atomic number for atom {row[0]!r}')
            atoms.append((row[0], row[1], z, float(row[7])))
        units[name] = (tuple(atoms),
                       tuple(tuple(float(v) for v in row) for row in sections.get((name, 'positions'), [])),
                       tuple((int(row[0]) - 1, int(row[1]) - 1) for row in sections.get((name, 'connectivity'), [])))
    return units


def read_units(path):
    """Return fresh, caller-owned dictionaries for every unit in an OFF library."""
    path = os.fspath(path)
    stamp = os.stat(path)
    return {name: dict(atoms=[dict(name=a, amber_type=t, atomic_number=z, initial_template_charge_e=q)
                              for a, t, z, q in atoms],
                       positions=[list(row) for row in positions], bonds=list(bonds))
            for name, (atoms, positions, bonds) in _parse(path, stamp.st_mtime_ns, stamp.st_size).items()}
