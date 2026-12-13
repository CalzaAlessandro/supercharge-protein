<h1 align="center">supercharge-protein</h1>

Unified progressive protein **cationization** (carboxyl amidation, `+2 e` per site) and
**anionization** (amine succinylation, `−2 e` per site), exporting validated structures
and force-field topologies for **Amber**, **OpenMM**, and **GROMACS**.

Unifies [`cationize-protein`](https://github.com/CalzaAlessandro/cationize-protein)
(`v1.2.0`) and [`anionize-protein`](https://github.com/CalzaAlessandro/anionize-protein)
(`v1.0.0`) on one shared core with **63 validated Amber-coherent RESP templates**
(`32` cationization + `28` anionization + `3` mixed bivalent terminal states `ASM`/`GLM`/`LYM`)
and mutually compatible custom torsion types (`JC` and `ZC`).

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

- [Two chemistries, one workflow](#two-chemistries-one-workflow)
- [Install (pip, Conda, Docker, Apptainer HPC)](#install-pip-conda-docker-apptainer-hpc)
- [Quick start](#quick-start)
- [Core CLI flags](#core-cli-flags)
- [Custom experimental site order (`--site-order`)](#custom-experimental-site-order---site-order)
- [Parameter libraries and validation](#parameter-libraries-and-validation)
- [HSA reference benchmarks](#hsa-reference-benchmarks)
- [Documentation](#documentation)
- [Citation & License](#citation--license)

## Two chemistries, one workflow

| Mode | Chemistry | Net shift / site | Default site ranking | Bundled RESP library | Custom torsion type |
|---|---|---:|---|---|---|
| **`cationize`** | Ethylenediamine carboxyl amidation (`−COO⁻ → −C(=O)−NH−CH₂−CH₂−NH₃⁺`) on Asp/Glu side chains and C termini | `+2 e` | Screened Coulomb (`coulomb`), optional `APBS` / `PBSA` (`accessible-boltzmann-v1`, probe `1.369 Å`) | **32** states (`parameters/cationize/`) | **`JC`** (`cationize_torsions.frcmod`) |
| **`anionize`** | Succinic anhydride amine succinylation (`−NH₃⁺ → −NH−C(=O)−CH₂−CH₂−COO⁻`) on Lys side chains and N termini | `−2 e` | Solvent-accessible volume (`accessible-volume-v1`, probe `1.4 Å`) | **28** states (`parameters/anionize/`) | **`ZC`** (`anionize_torsions.frcmod`) |

Both modes share the exact same structure-preparation, minimization, protonation, and
export pipeline:

1. **Fetch & prepare:** `fetch` (RCSB PDB + UniProt), optional `model` (MODELLER / ESMFold2), `check`, and `prepare` (PDBFixer heavy-atom repair, UniProt disulfide verification, PROPKA histidines).
2. **Rank & graft:** orientation-independent site ranking (or custom `--site-order`) + deterministic 60° steric rotamer search.
3. **Minimize:** OpenMM GBn2 (`--platform auto`, `--threads auto`) or optional serial Amber `sander`/`pmemd`, with `--restraint-atoms backbone` (MD) or `heavy` (crystal/docking).
4. **Audit & export:** PROPKA native protonation checks (holding introduced `+1` ammoniums or `−1` succinyl carboxylates fixed) and round-trip verified Amber (`parm7`/`rst7`, `protein.lib`, `parameters.frcmod`), OpenMM (`system.xml`, `state.json`), and split GROMACS (`system.top`, `system.gro`, `forcefield.itp`, `protein.itp`) exports across `ff14SB`, `ff19SB` (with CMAP), and `ff99SBildn`.

Installing `supercharge-protein` provides the unified `supercharge-protein` CLI **and**
drop-in backward-compatible `cationize-protein` and `anionize-protein` entrypoints.

## Install (pip, Conda, Docker, Apptainer HPC)

### Option A — Python (`pip` / `uv`, Python 3.11–3.14, 3.12 recommended)

```sh
python3.12 -m venv .venv
source .venv/bin/activate
pip install git+https://github.com/CalzaAlessandro/supercharge-protein.git

# Linux with NVIDIA CUDA 12:
pip install "supercharge-protein[cuda] @ git+https://github.com/CalzaAlessandro/supercharge-protein.git"
supercharge-protein doctor
```

### Option B — Conda / Mamba (zero compiler, ready to use)

```sh
# Core runtime (OpenMM, PDBFixer, PROPKA, ParmEd, all 60 templates)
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

# HPC Apptainer / Singularity single portable .sif file (zero module/PYTHONPATH conflicts):
apptainer build supercharge-protein.sif apptainer.def
apptainer run --nv supercharge-protein.sif doctor
```

See [docs/INSTALL.md](docs/INSTALL.md) and [docs/CONTAINERS.md](docs/CONTAINERS.md) for full instructions.

## Quick start

```sh
# Prepare a native PDB once
supercharge-protein prepare input.pdb -o prepared

# Progressive cationization (0, 25, 50, 75, 100%)
supercharge-protein cationize -i prepared/protein.pdb -o series_cationized \
  -f amber openmm gromacs

# Progressive anionization (0, 25, 50, 75, 100%)
supercharge-protein anionize -i prepared/protein.pdb -o series_anionized \
  -f amber openmm gromacs

# Mixed supercharging (computational ampholytic / charge-patterned model)
supercharge-protein mix -i prepared/protein.pdb -o mixed_cat25_ani25 \
  --cationize 25 --anionize 25 --order alternate --start-with cationize \
  -f amber openmm gromacs
```

> **Mixed-mode caveats:** (1) Sequential wet-lab EDC/ethylenediamine amidation and succinic anhydride acylation are not mutually orthogonal in one pot (introduced carboxylates and amines would cross-react without protecting-group or solid-phase masking); in silico, introduced arms stay locked against cross-reaction. (2) Because cationization ranks by electrostatic potential while anionization ranks by accessible volume, `--order alternate` (`--start-with cationize` vs `anionize`), `cationize-first`, and `anionize-first` can select different local site orders.

Or run the bundled dual-mode peptide smoke test (`Asp–Glu–Leu` + `Lys–Gly–Lys`):

```sh
python examples/quickstart/run_quickstart.py --mode both --output-dir work/quickstart
```

## Core CLI flags

`supercharge-protein cationize`, `anionize`, and `mix` share one consistent CLI (`supercharge-protein <command> --help` prints full options and examples):

| Flag | What it does | Options |
|---|---|---|
| `-i` / `--pdb` *(or `--topology` + `--coordinates`)* | Native protein input | `.pdb`, or `.parm7`/`.top`/`.psf`/`.xml` + matching coordinates |
| `-o` / `--output` | New run folder or verified run to resume | Directory path |
| `-p` / `--percentages` *(cat/an)* | Cumulative modification levels (`0%` always saved) | `25 50 75 100` (default) |
| `--cationize` / `--anionize` *(mix)* | Target percentages for each chemistry | `0..100` each; `--order alternate` (default), `cationize-first`, `anionize-first`; `--start-with cationize` (default) or `anionize` |
| `-f` / `--formats` | Force-field export formats | `amber` (default), `openmm`, `gromacs` |
| `--force-field` | Protein force field | `ff14SB` (default), `ff19SB` (with CMAP), `ff99SBildn` |
| `--solver` *(cationize / mix)* | Electrostatic potential model | `coulomb` (default), `apbs`, `pbsa` |
| `--protonation` / `--ph` | Native titratable group audit | `propka` (default) or `fixed` / `7.4` (default) |
| `--engine` | Energy minimization engine | `openmm` (default), `amber`, `sander`, `pmemd` |
| `--restraint-atoms` / `--restraint-k` | Restrained native atoms & spring constant | `backbone` (default, MD) or `heavy` (docking) / `10.0 kcal/(mol Å²)` (default) |
| `--min-tolerance` / `--min-steps` | Minimization convergence target & limit | `0.1 kcal/(mol Å)` (default) / `20000` (default) |
| `--platform` / `-j` `--threads` | OpenMM hardware & CPU threads | `auto` (`CUDA` → `OpenCL` → `CPU`) / `auto` or int |
| `--rerank-each-step` | Re-rank on minimized structure at every step | `--no-rerank-each-step` (default, planned) or `--rerank-each-step` |
| `--site-order` *(or `--cationize-site-order` / `--anionize-site-order`)* | Follow custom modification order | Plain text (`A:42`, `A:1:terminal`), CSV, or `SITE_ORDER.csv` |
| `--parameters` *(or `--cationize-parameters` / `--anionize-parameters` / `--mixed-parameters`)* | Custom user residue library (`.lib` + `manifest.json` + `.frcmod`) | Bundled library (default) or custom folder path |
| `-c` / `--config`, `--init-config`, `--write-config` | Load, generate, or save portable TOML config | Path to `.toml` file (supported on `cationize`, `anionize`, and `mix`) |

## Custom experimental site order (`--site-order`)

Supply experimental reactivity orders (for example from MS/proteomics) in plain text
(`A:199`, `A:LYS525`, `A:1:terminal`), custom CSV (`chain,residue[,group]`), or a saved
`SITE_ORDER.csv` for exact replay across machines. All entries are validated upfront
against the protein topology before minimization starts.

## Parameter libraries and validation

| Component | Cationization (`parameters/cationize/`) | Anionization (`parameters/anionize/`) | Mixed bivalent termini (`parameters/mixed/`) |
|---|---|---|---|
| Bundled states | **32** (Asp/Glu side + all 20 C-termini + HID/HIP/CYX/CYM + doubly modified C-term Asp/Glu) | **28** (Lys side/double + all 20 N-termini incl. Pro + HID/HIP/CYX/CYM) | **3** (`ASM` N-term Asp, `GLM` N-term Glu, `LYM` C-term Lys, `q = 0`) |
| RESP charges | `HF/6-31G(d) Pop=MK` two-conformer (PCM-opt + gas ESP for neutral zwitterions) | `HF/6-31G(d) Pop=MK` two-conformer, median ESP RRMS `0.024` (`0.013–0.042`) | `HF/6-31G(d) Pop=MK` two-conformer (PCM-opt + gas ESP), RRMS `0.026–0.035` |
| Custom alkyl-amide `CH₂` type | **`JC`** (`cationize_torsions.frcmod`): `C–N–JC–CT` barrier `5.41` vs QM `5.26 kcal/mol` (RMSE `0.215 kcal/mol`) | **`ZC`** (`anionize_torsions.frcmod`): `CT–ZC–N–C` barrier `5.67` vs QM `5.63 kcal/mol` (RMSE `0.094 kcal/mol`) | Uses both **`JC`** and **`ZC`** cleanly together |
| Cross-library safety | `JC` and `ZC` verified unused across all 429 Amber 25 & OpenMM types; native `PRO`/`HYP` untouched | Same | Same |
| Multi-FF verification | **96/96** (`32 × 3` FFs) verified vac + GBn2 + Amber 25 `tleap` | **84/84** (`28 × 3` FFs) verified vac + GBn2 + Amber 25 `tleap` | **9/9** (`3 × 3` FFs) verified vac + GBn2 + Amber 25 `tleap` |

## HSA reference benchmarks

End-to-end 585-residue human serum albumin (`1N5U`, 17 `CYX` disulfides preserved, `ff14SB`, pH `7.4` PROPKA):

| Target level | Cationization (99 carboxyls) | Anionization (60 amines) |
|---|---:|---:|
| `0%` (native) | 0 modified (`−14 e`) | 0 modified (`−14 e`) |
| `25%` | 25 modified (`+36 e`) | 15 modified (`−44 e`) |
| `50%` | 50 modified (`+86 e`) | 30 modified (`−74 e`) |
| `75%` | 74 modified (`+134 e`) | 45 modified (`−104 e`) |
| `100%` | 99 modified (`+183 e`) | 60 modified (`−134 e`) |

Portable HSA configs (`run_cationize.toml`, `run_anionize.toml`) and `1n5u_native_ready.pdb` are in [examples/HSA/README.md](examples/HSA/README.md).

## Documentation

- [Installation (`pip`, Conda, optional software)](docs/INSTALL.md)
- [Containers (Docker CPU/CUDA & Apptainer HPC `.sif`)](docs/CONTAINERS.md)
- [Quickstart (cationization & anionization peptides)](docs/QUICKSTART.md)
- [HSA example configs](examples/HSA/README.md)
- [Residue parameters overview](parameters/README.md)

## Citation & License

Citation metadata: [CITATION.cff](CITATION.cff). See [CHANGELOG.md](CHANGELOG.md) and [CONTRIBUTING.md](CONTRIBUTING.md).

Developed within the **NanoBio Interface Lab** at the Department of Chemistry "Giacomo Ciamician," Alma Mater Studiorum – University of Bologna, and the Preclinical & Translational Research in Oncology lab (PRO), IRCCS Azienda Ospedaliero–Universitaria di Bologna.

Licensed under the **Apache License, Version 2.0** ([LICENSE](LICENSE)). Third-party software and reference force fields retain their original terms and attribution.
