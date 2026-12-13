"""Run self-contained supercharge-protein quickstarts (cationize, anionize, or both)."""
from __future__ import annotations

import argparse
from pathlib import Path
import subprocess
import sys


def _count_pdb_atoms(path: Path) -> int:
    return sum(1 for line in path.read_text(encoding='utf-8').splitlines() if line.startswith(('ATOM  ', 'HETATM')))


def _run_mode(mode: str, pdb_path: Path, out_dir: Path, expected_0: int, expected_100: int) -> None:
    cmd_base = [sys.executable, '-c', 'from supercharge_protein.cli import main; raise SystemExit(main())']
    print(f'[Quickstart:{mode}] Checking {pdb_path.name}...')
    res_check = subprocess.run([*cmd_base, 'check', str(pdb_path)], capture_output=True, text=True, check=False)
    if res_check.returncode != 0:
        raise RuntimeError(f'PDB check failed for {mode}:\n{res_check.stderr}')
    print(f'[Quickstart:{mode}] {res_check.stdout.strip()}')

    print(f'[Quickstart:{mode}] Running progressive {mode} across 0/25/50/75/100%...')
    res_run = subprocess.run(
        [*cmd_base, mode, '--pdb', str(pdb_path), '--output', str(out_dir),
         '--force-field', 'ff14SB', '--formats', 'amber', 'openmm', 'gromacs'],
        capture_output=True, text=True, check=False,
    )
    if res_run.returncode != 0:
        raise RuntimeError(f'{mode} run failed:\n{res_run.stderr}')

    for stage in ('0', '25', '50', '75', '100'):
        assert (out_dir / stage).is_dir(), f'Missing stage {stage} in {out_dir}'
    a0 = _count_pdb_atoms(out_dir / '0/protein.pdb')
    a100 = _count_pdb_atoms(out_dir / '100/protein.pdb')
    assert a0 == expected_0, f'{mode}: expected {expected_0} baseline atoms, got {a0}'
    assert a100 == expected_100, f'{mode}: expected {expected_100} final atoms, got {a100}'
    exp = out_dir / '100/exports'
    for fname in ('system.xml', 'system.parm7', 'system.rst7', 'system.top', 'system.gro', 'forcefield.itp', 'protein.itp'):
        assert (exp / fname).is_file(), f'{mode}: missing export {fname}'
    print(f'[Quickstart:{mode}] Verified {a0} -> {a100} atoms and Amber/OpenMM/GROMACS exports in {out_dir}')


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mode', choices=('cationize', 'anionize', 'both'), default='both')
    parser.add_argument('--output-dir', type=Path, default=Path('work_quickstart'))
    args = parser.parse_args()

    checks_dir = Path(__file__).resolve().parents[2] / 'examples/pdb_checks'
    root = args.output_dir.resolve()
    modes = ('cationize', 'anionize') if args.mode == 'both' else (args.mode,)
    specs = {
        'cationize': (checks_dir / 'cationize_peptide.pdb', 46, 79),
        'anionize': (checks_dir / 'anionize_peptide.pdb', 54, 81),
    }
    for mode in modes:
        pdb, a0, a100 = specs[mode]
        _run_mode(mode, pdb, root / mode, a0, a100)
    print('[Quickstart] All requested checks passed.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
