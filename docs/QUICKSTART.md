# Quickstart

Run a two-minute verification on the bundled peptides, prepare and modify a
native protein structure, or configure reproducible runs with TOML files.

## Contents

- [1. Two-minute peptide smoke test](#1-two-minute-peptide-smoke-test)
- [2. Running on your own protein](#2-running-on-your-own-protein)
- [3. Mixed supercharging (`mix`)](#3-mixed-supercharging-mix)
- [4. Portable TOML configs](#4-portable-toml-configs)

## 1. Two-minute peptide smoke test

Run both progressive cationization (`Asp–Glu–Leu`, 3 carboxyls) and
anionization (`Lys–Gly–Lys`, 3 amines) from the repository root:

```sh
python examples/quickstart/run_quickstart.py --mode both --output-dir work/quickstart
```

Or invoke each subcommand directly:

```sh
# Cationization (Asp–Glu–Leu: 46 → 79 atoms, formal charge −2 e → +4 e)
supercharge-protein cationize \
  -i examples/pdb_checks/cationize_peptide.pdb \
  -o work/peptide_cationized \
  -f amber openmm gromacs

# Anionization (Lys–Gly–Lys: 54 → 81 atoms, formal charge +2 e → −4 e)
supercharge-protein anionize \
  -i examples/pdb_checks/anionize_peptide.pdb \
  -o work/peptide_anionized \
  -f amber openmm gromacs
```

Expected checkpoints:

| Checkpoint | Modified groups | Cationize (`Asp–Glu–Leu`) | Anionize (`Lys–Gly–Lys`) |
|---|---:|---|---|
| `0/` | 0 | 46 atoms, `−2 e` | 54 atoms, `+2 e` |
| `25/` | 1 | 57 atoms, `0 e` | 63 atoms, `0 e` |
| `50/` | 2 | 68 atoms, `+2 e` | 72 atoms, `−2 e` |
| `75/` | 2 | 68 atoms, `+2 e` | 72 atoms, `−2 e` |
| `100/` | 3 | 79 atoms, `+4 e` | 81 atoms, `−4 e` |

Every exported checkpoint contains `protein.pdb` plus `exports/` with Amber
(`system.parm7`, `system.rst7`, `protein.lib`, `parameters.frcmod`,
`rebuild.in`), OpenMM (`system.xml`, `state.json`), and split GROMACS
(`system.top`, `system.gro`, `forcefield.itp`, `protein.itp`).

## 2. Running on your own protein

`supercharge-protein` requires a clean, protein-only PDB (canonical amino
acids, single `MODEL`, no `altLoc`, no waters/ligands/ions, no chain breaks or
`< 0.5 Å` heavy-atom clashes). Run `fetch`, strip non-protein records, run
`check`, and run `prepare` once per protein before running `cationize`,
`anionize`, or `mix`:

```sh
# 1. Fetch a deposited PDB (and linked UniProt record/disulfides when unique)
supercharge-protein fetch --pdb 1AKI -o downloaded

# 2. Keep clean protein-only coordinates (MODEL 1, altLoc A or blank, no HETATM)
python3 -c '
from pathlib import Path
lines, in_m1 = [], True
for line in Path("downloaded/1AKI.pdb").read_text().splitlines():
    if line.startswith("MODEL "): in_m1 = line.split()[1] == "1"
    elif line.startswith("ENDMDL"):
        if in_m1: break
    elif in_m1 and (line.startswith(("SSBOND", "TER", "END"))
                    or (line.startswith("ATOM  ") and line[16] in (" ", "A"))):
        lines.append(line[:16] + (" " if line.startswith("ATOM  ") else line[16:17]) + line[17:])
Path("protein_only.pdb").write_text("\n".join(lines) + "\n")
'

# 3. Audit the cleaned PDB (read-only; catches clashes, gaps, bad SSBOND, non-standard residues)
supercharge-protein check protein_only.pdb

# 4. Repair missing side-chain/OXT atoms (PDBFixer), verify disulfides, assign His (PROPKA)
supercharge-protein prepare protein_only.pdb \
  --uniprot-record downloaded/uniprot.json \
  -o prepared

# 5a. Progressive cationization (0, 25, 50, 75, 100%)
supercharge-protein cationize -i prepared/protein.pdb -o series_cat -f amber openmm gromacs

# 5b. Progressive anionization (0, 25, 50, 75, 100%)
supercharge-protein anionize -i prepared/protein.pdb -o series_ani -f amber openmm gromacs
```

> **If `check` reports errors:**
> - Missing side chains, missing `OXT`, unspecified `HIS`, or missing hydrogens:
>   proceed directly to `prepare` (it repairs missing side-chain/terminal atoms
>   and assigns `HID`/`HIE`/`HIP` without moving existing heavy atoms).
> - Missing loops or backbone (`peptide_chain_gap`): rebuild first with
>   `supercharge-protein model --method modeller` (or `esmfold`) using
>   `downloaded/uniprot.fasta`, then re-run `check` and `prepare`.
> - Other issues (waters/ligands, `MSE`, `altLoc`, multi-`MODEL`, `< 0.5 Å` clashes):
>   see the error-by-error troubleshooting table in
>   [docs/CLI_REFERENCE.md](CLI_REFERENCE.md#input-pdb-requirements-and-troubleshooting)
>   (and Section 6 for re-attaching ligands/cofactors after supercharging).

For crystal structures headed into molecular docking, add
`--restraint-atoms heavy` so all unmodified native heavy atoms stay anchored
near crystal coordinates while hydrogens and grafted arms relax.

## 3. Mixed supercharging (`mix`)

Combine carboxyl amidation and amine succinylation in one run:

```sh
# Default: proportional alternation starting from cationize (unperturbed native electrostatics)
supercharge-protein mix -i prepared/protein.pdb -o mixed_alt \
  --cationize 25 --anionize 25 --order alternate --start-with cationize \
  -f amber openmm gromacs

# Or start alternation from anionize:
supercharge-protein mix -i prepared/protein.pdb -o mixed_alt_ani \
  --cationize 25 --anionize 25 --order alternate --start-with anionize

# Sequential orders (apply one chemistry first, then the other):
supercharge-protein mix -i prepared/protein.pdb -o mixed_cat_first \
  --cationize 50 --anionize 25 --order cationize-first
```

In `--order alternate`, the final checkpoint lives under
`mixed_alt/alt_cat25_ani25/` alongside `SITE_ORDER_MIX.csv`,
`SITE_ORDER_CATIONIZE.csv`, `SITE_ORDER_ANIONIZE.csv`, and
`MIX_COMPLETE.json`. In sequential orders (`cationize-first` or
`anionize-first`), top-level `0/`, `<first><p1>/` (for example `cat50/`), and
`<first><p1>_<second><p2>/` (for example `cat50_ani25/`) hold the baseline,
intermediate, and final states, while full stage checkpoints live under
`internal/stage1_<mode>/` and `internal/stage2_<mode>/`. Both chemistries also
resolve bivalent terminal residues via the bundled `ASM`, `GLM`, and `LYM`
templates. See [METHODS_AND_CAVEATS.md](METHODS_AND_CAVEATS.md) for the
physical caveats of mixed supercharging.

## 4. Portable TOML configs

Every run writes `OUTPUT/run.toml` on completion. You can also scaffold an
annotated template for any mode, edit it, and override individual flags on the
command line:

```sh
supercharge-protein cationize --init-config run_cat.toml
supercharge-protein anionize  --init-config run_ani.toml
supercharge-protein mix       --init-config run_mix.toml

supercharge-protein mix -c run_mix.toml --start-with anionize -o mixed_alt_ani
```

See [examples/HSA/README.md](../examples/HSA/README.md) for ready-to-run
585-residue HSA templates (`run_cationize.toml`, `run_anionize.toml`,
`run_mix.toml`).
