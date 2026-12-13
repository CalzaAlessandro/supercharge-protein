<h1 align="center">supercharge-protein</h1>

Unified progressive protein **cationization** (carboxyl amidation, `+2 e` per site),
**anionization** (amine succinylation, `−2 e` per site), and **mixed ampholytic
charge patterning**, exporting validated structures and force-field topologies for
**Amber**, **OpenMM**, and **GROMACS**.

Combines [`cationize-protein`](https://github.com/CalzaAlessandro/cationize-protein)
(`v1.2.0`) and [`anionize-protein`](https://github.com/CalzaAlessandro/anionize-protein)
(`v1.0.0`) on one shared core with **63 validated Amber-coherent RESP templates**
(`32` cationization + `28` anionization + `3` mixed bivalent terminal states
`ASM`/`GLM`/`LYM`) and mutually compatible custom alkyl-amide carbon types
(`JC` and `ZC`).

<p align="center">
  <a href="https://github.com/CalzaAlessandro/supercharge-protein/actions/workflows/tests.yml"><img src="https://img.shields.io/github/actions/workflow/status/CalzaAlessandro/supercharge-protein/tests.yml?branch=main&amp;style=flat&amp;label=Tests" alt="Software tests"></a>
  <a href="pyproject.toml"><img src="https://img.shields.io/badge/Python-3.11%E2%80%933.14-58616B?style=flat" alt="Python: 3.11 to 3.14"></a>
  <a href="pyproject.toml"><img src="https://img.shields.io/badge/Version-v1.0.0-2E7D32?style=flat" alt="Version: v1.0.0"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-Apache--2.0-607D8B?style=flat" alt="License: Apache-2.0"></a>
</p>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/banner_dark.webp">
  <img src="docs/images/banner.webp" width="100%" alt="Symmetric diagram showing native protein branching left into anionized (−) and right into cationized (+) states">
</picture>

## Contents

- [Three modes, one workflow](#three-modes-one-workflow)
- [Install (pip, Conda, Docker, Apptainer HPC)](#install-pip-conda-docker-apptainer-hpc)
- [Quick start](#quick-start)
- [Preparing your starting PDB](#preparing-your-starting-pdb)
- [Core CLI flags](#core-cli-flags)
- [Scaling & benchmarks](#scaling--benchmarks)
- [Custom experimental site order (`--site-order`)](#custom-experimental-site-order---site-order)
- [Parameter libraries and validation](#parameter-libraries-and-validation)
- [HSA reference benchmarks](#hsa-reference-benchmarks)
- [Documentation](#documentation)
- [Citation](#citation)
- [Contributing](#contributing)
- [License](#license)

## Three modes, one workflow

| Mode | Target & chemistry | Shift / site | Default ranking | Templates | Type |
|---|---|---:|---|---:|---|
| **`cationize`** | Asp/Glu + C-term amidation (`−COO⁻ → −C(=O)−NH−(CH₂)₂−NH₃⁺`) | `+2 e` | `coulomb` (`apbs`/`pbsa` opt.) | **32** | `JC` |
| **`anionize`** | Lys + N-term succinylation (`−NH₃⁺ → −NH−C(=O)−(CH₂)₂−COO⁻`) | `−2 e` | Accessible volume (`1.4 Å`) | **28** | `ZC` |
| **`mix`** | Combined (`alternate`, `cationize-first`, `anionize-first`) | `+2` / `−2 e` | Mode-specific per step | **63** (`+3`) | `JC`+`ZC` |

All three modes share the same preparation, minimization, protonation, and export
pipeline:

1. **Fetch & prepare:** `fetch` (RCSB PDB + UniProt), optional `model`
   (MODELLER or ESMFold2), `check`, and `prepare` (PDBFixer heavy-atom repair,
   UniProt disulfide verification, PROPKA histidine states).
2. **Rank & graft:** orientation-independent site ranking (or custom
   `--site-order`) followed by deterministic 60° steric rotamer search.
3. **Minimize:** OpenMM GBn2 (`--platform auto`, `-j auto`) or optional serial
   Amber `sander`/`pmemd`, with `--restraint-atoms backbone` (MD default) or
   `heavy` (crystal/docking preservation).
4. **Audit & export:** PROPKA native protonation checks (holding introduced
   `+1` ammoniums and `−1` succinyl carboxylates fixed) and round-trip verified
   Amber (`parm7`/`rst7`, `protein.lib`, `parameters.frcmod`), OpenMM
   (`system.xml`, `state.json`), and split GROMACS (`system.top`, `system.gro`,
   `forcefield.itp`, `protein.itp`) exports across `ff14SB`, `ff19SB` (with
   CMAP), and `ff99SBildn`.

Installing `supercharge-protein` provides the unified `supercharge-protein` CLI
together with backward-compatible `cationize-protein` and `anionize-protein`
entrypoints.

## Install (pip, Conda, Docker, Apptainer HPC)

### Option A — Python (`pip` / `uv`, Python 3.11–3.14, 3.12 recommended)

Runs directly out of the box with OpenMM, screened Coulomb ranking, PDBFixer,
PROPKA, ParmEd, and all 63 bundled templates:

```sh
python3.12 -m venv .venv
source .venv/bin/activate
pip install git+https://github.com/CalzaAlessandro/supercharge-protein.git

# Linux with an NVIDIA CUDA 12 GPU:
pip install "supercharge-protein[cuda] @ git+https://github.com/CalzaAlessandro/supercharge-protein.git"
supercharge-protein doctor
```

### Option B — Conda / Mamba (no C++ compiler required)

```sh
# Core runtime (OpenMM, PDBFixer, PROPKA, ParmEd, all 63 templates)
mamba env create -f https://raw.githubusercontent.com/CalzaAlessandro/supercharge-protein/main/environment.yml
conda activate supercharge-protein
supercharge-protein doctor

# Complete bundle (+ APBS, AmberTools sander/pbsa/tleap, and RDKit)
mamba env create -f https://raw.githubusercontent.com/CalzaAlessandro/supercharge-protein/main/environment-full.yml
conda activate supercharge-protein-full
supercharge-protein doctor
```

### Option C — Ready-to-use Containers (Docker & HPC Apptainer/Singularity)

```sh
# Docker (CPU core, full + APBS/AmberTools, or CUDA 12 GPU):
docker build --target full -t supercharge-protein:full .
docker run --rm -v "$PWD:/work" supercharge-protein:full doctor

# HPC Apptainer / Singularity single portable .sif image (clears host PYTHONPATH):
apptainer build --fakeroot supercharge-protein.sif apptainer.def
apptainer run --nv supercharge-protein.sif doctor
```

See [docs/INSTALL.md](docs/INSTALL.md) and [docs/CONTAINERS.md](docs/CONTAINERS.md)
for full setup details and optional software (`APBS`, `AmberTools`, `GROMACS`,
`MODELLER`, `ESMFold2`).

## Quick start

```sh
# 1. Prepare a native protein-only PDB once
supercharge-protein prepare input.pdb -o prepared

# 2. Progressive cationization (0, 25, 50, 75, 100%)
supercharge-protein cationize -i prepared/protein.pdb -o series_cationized \
  -f amber openmm gromacs

# 3. Progressive anionization (0, 25, 50, 75, 100%)
supercharge-protein anionize -i prepared/protein.pdb -o series_anionized \
  -f amber openmm gromacs

# 4. Mixed supercharging (computational ampholytic / charge-patterned model)
supercharge-protein mix -i prepared/protein.pdb -o mixed_cat25_ani25 \
  --cationize 25 --anionize 25 --order alternate --start-with cationize \
  -f amber openmm gromacs
```

> **Mixed-mode scientific caveats:**
> 1. **Wet-lab orthogonality:** Sequential one-pot EDC/ethylenediamine amidation and succinic anhydride acylation are not mutually orthogonal in solution (introduced carboxylates and amines would cross-react without protecting-group or solid-phase masking). In silico, introduced side chains stay locked against cross-reaction to model charge-patterned ampholytic constructs.
> 2. **Order dependence:** Because `cationize` ranks by electrostatic potential while `anionize` ranks by solvent-accessible volume, `--order alternate` (`--start-with cationize` vs `anionize`), `cationize-first`, and `anionize-first` can select different local site orders. Starting with `cationize` evaluates step 1 on the unperturbed native electrostatic field. See [docs/METHODS_AND_CAVEATS.md](docs/METHODS_AND_CAVEATS.md).

To verify a fresh local installation immediately on the bundled peptides
(`Asp–Glu–Leu` and `Lys–Gly–Lys`):

```sh
python examples/quickstart/run_quickstart.py --mode both --output-dir work/quickstart
```

## Preparing your starting PDB

`cationize`, `anionize`, and `mix` expect a **clean, protein-only PDB** (or a
protein-only `--topology` + `--coordinates` pair from Amber, GROMACS, or
OpenMM):

- **Allowed:** canonical amino acids (`≥ 2` residues per chain), optional
  `SSBOND` and `TER` records, multimers, and PDB insertion codes. Hydrogens are
  optional (rebuilt and minimized automatically at the `0%` baseline).
- **Must be cleaned first:** waters, ions, ligands, glycans (`HETATM`),
  alternate conformers (`altLoc`), multiple NMR `MODEL` blocks, non-standard
  residues (e.g. `MSE`), missing backbone/loop segments, and severe heavy-atom
  overlaps (`< 0.5 Å`).

End-to-end setup starting from a raw crystal or NMR PDB:

```sh
# 1. Fetch a PDB and linked UniProt metadata/disulfides (optional)
supercharge-protein fetch --pdb 1AKI -o downloaded

# 2. Strip HETATM (waters/ions/ligands), keep MODEL 1 and altLoc A (or blank)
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

# 3. Audit the cleaned structure (read-only; lists exact errors & fixes)
supercharge-protein check protein_only.pdb

# 4. Repair missing side chains/OXT, check CYX disulfides, assign HID/HIE/HIP
supercharge-protein prepare protein_only.pdb \
  --uniprot-record downloaded/uniprot.json \
  -o prepared
```

Pass `prepared/protein.pdb` to `cationize`, `anionize`, or `mix`. Because
`prepare` is conservative (`0.0 Å` heavy-atom drift), it never silently guesses
missing loops or drops ligands: if `check` flags a missing loop
(`peptide_chain_gap`), rebuild it first with `supercharge-protein model`
(`MODELLER` or `ESMFold2`), and if you stripped a ligand or cofactor, re-attach
it to the exported topology afterward. See the error-by-error troubleshooting
table and complex re-assembly guide in
[docs/CLI_REFERENCE.md](docs/CLI_REFERENCE.md#input-pdb-requirements-and-troubleshooting).

## Core CLI flags

`supercharge-protein cationize`, `anionize`, and `mix` share one consistent CLI
interface (run `supercharge-protein <command> --help` for full examples, or see
[docs/CLI_REFERENCE.md](docs/CLI_REFERENCE.md)):

| Flag | Purpose | Options |
|---|---|---|
| `-i`, `--pdb` | Native protein input (or `--topology` + `--coordinates`) | `.pdb` or topology + coords |
| `-o`, `--output` | New run folder or verified run to resume | Directory path |
| `-p`, `--percentages` | Cumulative targets for `cationize`/`anionize` (`0%` always saved) | `25 50 75 100` (default) |
| `--cationize` / `--anionize` | `mix` targets + `--order` / `--start-with` | `0..100`; `alternate` (default) / `cationize` (default) |
| `-f`, `--formats` | Force-field exports (`protein.pdb` + OpenMM always kept) | `amber` (default), `openmm`, `gromacs` |
| `--force-field` | Protein force field | `ff14SB` (default), `ff19SB` (CMAP), `ff99SBildn` |
| `--solver` | Electrostatics model (`cationize`/`mix`) | `coulomb` (default), `apbs`, `pbsa` |
| `--protonation` / `--ph` | Native titratable group audit | `propka` (default), `fixed` / `7.4` (default) |
| `--engine` | Energy minimization engine | `openmm` (default), `amber`, `sander`, `pmemd` |
| `--restraint-atoms` / `--restraint-k` | Harmonic restraints during minimization (always minimized) | `backbone` (default, MD), `heavy` (docking), `none` (free) / `10.0` |
| `--min-tolerance` / `--min-steps` | Convergence tolerance & iteration cap | `0.1 kcal/(mol Å)` / `20000` (defaults) |
| `--platform` / `-j` `--threads` | OpenMM hardware & CPU threads | `auto` (`CUDA`→`OpenCL`→`CPU`) / `auto` or int |
| `--rerank-each-step` | Re-rank after every minimization step | `False` (default, planned) or `True` |
| `--site-order` | Custom site order (`--cationize/anionize-site-order` in `mix`) | Text (`A:42`), CSV, or `SITE_ORDER.csv` |
| `--parameters` | Custom chemistry library ([guide](docs/CUSTOM_PARAMETERS.md)) | Bundled (default) or custom folder |
| `-c`, `--init-config`, `--write-config` | Load, scaffold, or save TOML config | `.toml` path (`cationize`, `anionize`, `mix`) |

<details>
<summary><b>Subcommands and advanced physics flags</b></summary>

#### Helper subcommands

| Command | Purpose |
|---|---|
| `fetch` | Download RCSB PDB and/or UniProt sequence & disulfide record |
| `model` | Optional missing-loop modeling (`MODELLER` or `ESMFold2`) |
| `check` | Read-only PDB geometry, chain, disulfide, and clash audit |
| `prepare` | PDBFixer heavy-atom repair, UniProt `CYX` check, PROPKA histidines |
| `pack-library` | Package custom `.lib` + `.frcmod` into verified `manifest.json` |
| `doctor` | Report Python runtime, GPUs, 63 templates, and external binaries |

#### Advanced physics, solver, and minimization flags

| Flag | Scope | Default |
|---|---|---|
| `--probe-radius` (`--cationize/anionize-probe-radius`) | Accessible sampling probe radius (Å) | `1.369` / `1.4` |
| `--sampling-spacing` / `--sphere-radius` | Sampling lattice spacing / sphere radius (Å) | `1.0` / `5.0` |
| `--temperature` / `--solvent-dielectric` / `--salt` | Electrostatics T (K) / ε / ionic strength (M) | `298.0` / `78.5` / `0.15` |
| `--solute-dielectric` / `--pb-ion-radius` / `--pb-spacing` | PB interior ε / Stern radius (Å) / grid (Å) | `2.0` / `2.0` / `0.75` |
| `--apbs` / `--pbsa` / `--pbsa-nonlinear` / `--keep-maps` | External PB executables, nonlinear mode, `.dx` maps | Auto / `False` / `False` |
| `--engine-executable` / `--beam-width` | Amber `sander`/`pmemd` path / rotamer beam width | Auto / `8` |
| `--export-every-step` / `-v` `--verbose` | Export every individual step / debug logging | `False` / `False` |

</details>

> **Minimization & restraints:** GBn2 energy minimization always runs at baseline and after every modification step. By default, native `backbone` atoms (`N/CA/C/O` + `CYX` disulfides) are harmonically restrained at `10.0 kcal/(mol Å²)`. Use `--restraint-atoms heavy` to anchor all unmodified crystal heavy atoms (docking), or `--restraint-atoms none` for unrestrained minimization.

## Scaling & benchmarks

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/scaling_dark.png">
  <img src="docs/images/scaling.png" width="100%" alt="Three-panel scaling chart showing wall time from 46 to 4,044 residues, solver cost comparison (coulomb vs apbs and pbsa), and GPU vs CPU speedup on HSA 1N5U">
</picture>

Measured across 9 proteins (`46` to `4,044` residues; `1CRN` to `1DP0`) with
OpenMM GBn2 + `coulomb`. Full timing, memory, and solver trade-off tables live
in [docs/BENCHMARKS.md](docs/BENCHMARKS.md).

## Custom experimental site order (`--site-order`)

When experimental modification priorities (for example from proteomics or mass
spectrometry) are available, pass `--site-order PATH` (or
`--cationize-site-order` / `--anionize-site-order` in `mix`):

```sh
supercharge-protein cationize -i prepared/protein.pdb -o out_exp --site-order my_sites.txt
```

Accepted formats (all entries validated upfront; unmentioned sites fall back to
the built-in ranking rule). When a terminal residue carries **two reactive groups
of the same chemistry** — a C-terminal `ASP`/`GLU` in `cationize` (side-chain
`−COO⁻` + C-terminal `−COO⁻`) or an N-terminal `LYS` in `anionize` (N-terminal
`−NH₃⁺` + side-chain `−NH₃⁺`) — list each group explicitly with `side` and
`terminal` (omitting the group on a bivalent terminus raises an ambiguity error):

- **Plain-text list** (`my_sites.txt`, `#` comments ignored; chain optional for
  single-chain inputs):
  ```text
  # chain:residue[:side|terminal] — cationize example with bivalent C-term GLU585
  A:56
  A:GLU60
  A:585:terminal    # C-terminal alpha-carboxyl of GLU585
  A:585:side        # side-chain carboxyl of the same GLU585 (distinct step)
  ```
- **Custom CSV** (`my_sites.csv`, `residue` required; `chain`, `residue_name`,
  `group`, `step` optional; leave `group` empty for non-bivalent residues):
  ```csv
  chain,residue,group
  A,1,terminal
  A,1,side
  A,56,
  A,60,side
  ```
  *(Here `A,1` is a bivalent N-terminal `LYS` in `anionize`, modified first at
  the N-terminal α-amine and then at its ε-amine side chain; `A,56` has only one
  reactive group so `group` may be left blank.)*
- **Saved `SITE_ORDER.csv`** from a previous run for exact cross-machine replay.

## Parameter libraries and validation

| Library | States | RESP ESP RRMS | Custom type & QM barrier |
|---|---:|---|---|
| **Cationize** (`parameters/cationize/`) | **32** | `0.028` median (`0.055–0.100` neutral) | `JC`: `5.41` vs `5.26 kcal/mol` (RMSE `0.215`) |
| **Anionize** (`parameters/anionize/`) | **28** | `0.024` median (`0.013–0.042`) | `ZC`: `5.67` vs `5.63 kcal/mol` (RMSE `0.094`) |
| **Mixed termini** (`parameters/mixed/`) | **3** (`ASM`/`GLM`/`LYM`) | `0.026–0.035` (`q = 0 e`) | Uses both `JC` + `ZC` |

Both `JC` and `ZC` are verified unused across all 429 Amber 25 & OpenMM atom
types, leaving native `PRO`/`HYP` untouched. Full QM/RESP provenance, torsion
benchmarks, and explicit-water dipeptide MD validation live in
[docs/PARAMETERS.md](docs/PARAMETERS.md).

## HSA reference benchmarks

End-to-end 585-residue human serum albumin (`1N5U`, 17 `CYX` disulfides
preserved, `ff14SB`, pH `7.4` PROPKA, `--restraint-atoms backbone`):

| Target level | Cationization (99 carboxyls) | Anionization (60 amines) |
|---|---:|---:|
| `0%` (native) | 0 modified (`−14 e`) | 0 modified (`−14 e`) |
| `25%` | 25 modified (`+36 e`) | 15 modified (`−44 e`) |
| `50%` | 50 modified (`+86 e`) | 30 modified (`−74 e`) |
| `75%` | 74 modified (`+134 e`) | 45 modified (`−104 e`) |
| `100%` | 99 modified (`+183 e`) | 60 modified (`−134 e`) |

Portable HSA TOML configs (`run_cationize.toml`, `run_anionize.toml`,
`run_mix.toml`) and `1n5u_native_ready.pdb` are in
[examples/HSA/README.md](examples/HSA/README.md).

## Documentation

- [Installation (`pip`, Conda, optional software)](docs/INSTALL.md)
- [Containers (Docker CPU/CUDA & Apptainer HPC `.sif`)](docs/CONTAINERS.md)
- [Quickstart (cationization, anionization & mixed walkthrough)](docs/QUICKSTART.md)
- [CLI Reference, Inputs, Outputs & Complexes](docs/CLI_REFERENCE.md)
- [Methods, Ranking Rules & Mixed-Mode Caveats](docs/METHODS_AND_CAVEATS.md)
- [Performance, Scaling & Solver Trade-offs](docs/BENCHMARKS.md)
- [Parameter Libraries, QM Torsions & Validation](docs/PARAMETERS.md)
- [Custom Parameters & Re-Parameterization Guide](docs/CUSTOM_PARAMETERS.md)
- [Bundled parameters directory overview](parameters/README.md)
- [HSA example configs](examples/HSA/README.md)

## Citation

If you use `supercharge-protein` or its bundled RESP/torsion parameter libraries
in published work, please cite it using the reference below (machine-readable
metadata in [CITATION.cff](CITATION.cff)):

```text
Calza, A. (2026). supercharge-protein: Unified Progressive Protein Cationization and Anionization (Version 1.0.0) [Computer software]. https://github.com/CalzaAlessandro/supercharge-protein
```

```bibtex
@software{calza2026superchargeprotein,
  author  = {Calza, Alessandro},
  title   = {{supercharge-protein: Unified Progressive Protein Cationization and Anionization}},
  version = {1.0.0},
  year    = {2026},
  month   = dec,
  license = {Apache-2.0},
  url     = {https://github.com/CalzaAlessandro/supercharge-protein}
}
```

Developed within the **NanoBio Interface Lab** at the Department of Chemistry
"Giacomo Ciamician," Alma Mater Studiorum – University of Bologna, and the
Preclinical & Translational Research in Oncology lab (PRO), IRCCS Azienda
Ospedaliero–Universitaria di Bologna.

## Contributing

Bug reports, new chemistry parameter libraries, documentation improvements, and
pull requests are welcome — see [CONTRIBUTING.md](CONTRIBUTING.md) for
development setup, testing, and submission guidelines, and
[CHANGELOG.md](CHANGELOG.md) for release history.

## License

Licensed under the **Apache License, Version 2.0** ([LICENSE](LICENSE)).
Third-party software and reference force fields retain their original terms and
attribution.
