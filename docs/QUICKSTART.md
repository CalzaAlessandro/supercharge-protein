# Quickstart

Run both progressive **cationization** (`Asp–Glu–Leu` reference peptide, 3
carboxyls) and **anionization** (`Lys–Gly–Lys` reference peptide, 3 amines) in
a single command:

```sh
python examples/quickstart/run_quickstart.py --mode both --output-dir work/quickstart
```

Or run each mode directly from the CLI:

```sh
# Cationization (Asp-Glu-Leu: 46 -> 79 atoms, formal charge -2 e -> +4 e)
supercharge-protein cationize \
  --pdb examples/pdb_checks/cationize_peptide.pdb \
  --output work/peptide_cationized \
  --formats amber openmm gromacs

# Anionization (Lys-Gly-Lys: 54 -> 81 atoms, formal charge +2 e -> -4 e)
supercharge-protein anionize \
  --pdb examples/pdb_checks/anionize_peptide.pdb \
  --output work/peptide_anionized \
  --formats amber openmm gromacs
```

Expected checkpoints:

| Checkpoint | Modified groups | Cationize (`Asp–Glu–Leu`) | Anionize (`Lys–Gly–Lys`) |
|---|---:|---|---|
| `0/` | 0 | 46 atoms, `−2 e` | 54 atoms, `+2 e` |
| `25/` | 1 | 57 atoms, `0 e` | 63 atoms, `0 e` |
| `50/` | 2 | 68 atoms, `+2 e` | 72 atoms, `−2 e` |
| `75/` | 2 | 68 atoms, `+2 e` | 72 atoms, `−2 e` |
| `100/` | 3 | 79 atoms, `+4 e` | 81 atoms, `−4 e` |

Every exported checkpoint contains `protein.pdb` plus `exports/` with OpenMM
(`system.xml`, `state.json`), Amber (`system.parm7`, `system.rst7`,
`protein.lib`, `parameters.frcmod`), and split GROMACS (`system.top`,
`system.gro`, `forcefield.itp`, `protein.itp`).
