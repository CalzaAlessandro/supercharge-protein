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
- [Core CLI flags](#core-cli-flags)
- [Performance and solver trade-offs](#performance-and-solver-trade-offs)
- [Custom experimental site order (`--site-order`)](#custom-experimental-site-order---site-order)
- [Parameter libraries and validation](#parameter-libraries-and-validation)
- [HSA reference benchmarks](#hsa-reference-benchmarks)
- [Documentation](#documentation)
- [Citation & License](#citation--license)

## Three modes, one workflow

| Mode | Chemistry | Net shift / site | Default site ranking | Bundled RESP library | Custom torsion type |
|---|---|---:|---|---|---|
| **`cationize`** | Ethylenediamine carboxyl amidation (`−COO⁻ → −C(=O)−NH−CH₂−CH₂−NH₃⁺`) on Asp/Glu side chains and C termini | `+2 e` | Screened Coulomb (`coulomb`), optional `apbs` / `pbsa` (`accessible-boltzmann-v1`, probe `1.369 Å`) | **32** states (`parameters/cationize/`) | **`JC`** (`cationize_torsions.frcmod`) |
| **`anionize`** | Succinic anhydride amine succinylation (`−NH₃⁺ → −NH−C(=O)−CH₂−CH₂−COO⁻`) on Lys side chains and N termini | `−2 e` | Solvent-accessible volume (`accessible-volume-v1`, probe `1.4 Å`) | **28** states (`parameters/anionize/`) | **`ZC`** (`anionize_torsions.frcmod`) |
| **`mix`** | Combined cationization and anionization (`alternate`, `cationize-first`, or `anionize-first`) | `+2 e` / `−2 e` (`0 e` on bivalent termini) | Mode-specific ranking per step (`--start-with cationize` or `anionize`) | All **63** states (adds `ASM`, `GLM`, `LYM` in `parameters/mixed/`) | **`JC` + `ZC`** together |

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

## Core CLI flags

`supercharge-protein cationize`, `anionize`, and `mix` share one consistent CLI
interface (run `supercharge-protein <command> --help` for full examples, or see
[docs/CLI_REFERENCE.md](docs/CLI_REFERENCE.md)):

| Flag | What it does | Options |
|---|---|---|
| `-i` / `--pdb` *(or `--topology` + `--coordinates`)* | Native protein input | `.pdb`, or `.parm7`/`.top`/`.psf`/`.xml` + matching coordinates |
| `-o` / `--output` | New run folder or verified run folder to resume | Directory path |
| `-p` / `--percentages` *(cat / ani)* | Cumulative modification levels (`0%` always saved) | `25 50 75 100` (default) |
| `--cationize` / `--anionize` *(mix)* | Target percentages per chemistry | `0..100` each; `--order alternate` (default), `cationize-first`, `anionize-first`; `--start-with cationize` (default) or `anionize` |
| `-f` / `--formats` | Force-field export formats (`protein.pdb` + OpenMM XML/JSON always kept) | `amber` (default), `openmm`, `gromacs` |
| `--force-field` | Protein force field | `ff14SB` (default), `ff19SB` (with CMAP), `ff99SBildn` |
| `--solver` *(cationize / mix)* | Electrostatic potential model | `coulomb` (default, built-in), `apbs`, `pbsa` |
| `--protonation` / `--ph` | Native titratable group audit | `propka` (default) or `fixed` / `7.4` (default) |
| `--engine` | Energy minimization engine | `openmm` (default), `amber`, `sander`, `pmemd` |
| `--restraint-atoms` / `--restraint-k` | Restrained native atoms & harmonic force constant | `backbone` (default, MD) or `heavy` (docking) / `10.0 kcal/(mol Å²)` (default) |
| `--min-tolerance` / `--min-steps` | Minimization RMS force target & iteration cap | `0.1 kcal/(mol Å)` (default) / `20000` (default) |
| `--platform` / `-j` `--threads` | OpenMM hardware & CPU thread count | `auto` (default: `CUDA` → `OpenCL` → `CPU`) / `auto` (default) or int |
| `--rerank-each-step` | Re-rank remaining sites on the minimized structure at each step | `--no-rerank-each-step` (default, planned) or `--rerank-each-step` *(always on in `mix --order alternate`)* |
| `--site-order` *(or `--cationize-site-order` / `--anionize-site-order`)* | Prescribe an explicit site modification order | Plain text (`A:42`, `A:1:terminal`), CSV, or saved `SITE_ORDER.csv` |
| `--parameters` *(or `--cationize-parameters` / `--anionize-parameters` / `--mixed-parameters`)* | Custom user residue library — refit existing templates or plug in new carboxyl/amine chemistries (supports `"allow_partial": true` and custom `*.frcmod`) | Bundled library (default) or custom folder ([guide](docs/CUSTOM_PARAMETERS.md)) |
| `-c` / `--config`, `--init-config`, `--write-config` | Load, scaffold, or save portable TOML settings | `.toml` file path (supported on `cationize`, `anionize`, and `mix`) |

<details>
<summary><b>Subcommands and advanced physics flags</b></summary>

- **Helper subcommands:** `fetch` (RCSB PDB + UniProt), `model` (`MODELLER` / `ESMFold2`), `check` (read-only PDB audit), `prepare` (PDBFixer + PROPKA + UniProt disulfides), `pack-library` (package custom `.lib` + `.frcmod` chemistries into a verified `manifest.json`), `doctor` (dependencies, GPUs, bundled libraries, external binaries).
- **Advanced flags on `cationize` / `anionize` / `mix`:** `--probe-radius` (`--cationize-probe-radius` `1.369 Å`, `--anionize-probe-radius` `1.4 Å`), `--sampling-spacing` (`1.0 Å`), `--sphere-radius` (`5.0 Å`), `--temperature` (`298.0 K`), `--solvent-dielectric` (`78.5`), `--salt` (`0.15 M`), `--solute-dielectric` (`2.0`), `--pb-ion-radius` (`2.0 Å`), `--pb-spacing` (`0.75 Å`), `--apbs`, `--pbsa`, `--pbsa-nonlinear`, `--keep-maps`, `--engine-executable`, `--beam-width` (`8`), `--export-every-step`, `-v`/`--verbose`.

</details>

## Performance and solver trade-offs

Default settings pair **OpenMM GBn2** (`--platform auto`) with analytical
screened-Coulomb ranking (`--solver coulomb`, cationization) or solvent-accessible
volume ranking (`accessible-volume-v1`, anionization). External Poisson–Boltzmann
solvers (`--solver apbs`, `--solver pbsa`) add explicit solute/solvent dielectric
boundaries (`ε_in = 2.0`, `ε_out = 78.5`) at higher computational cost.

| Setting | Fast default | Higher physical detail / constraint | Measured trade-off |
|---|---|---|---|
| **Electrostatics solver** *(cationize / mix)* | `coulomb` (analytical, incremental updates, zero external installs) | `apbs` or `pbsa` (3D finite-difference PB grid with dielectric cavity) | On 129-aa lysozyme (`1AKI`, 16-core CPU): planning takes `0.96 s` (`coulomb`, `250 MiB` RSS) vs `8.4 s` (`apbs`, ~9× slower, `576 MiB` RSS) and `12.3 s` (`pbsa`, ~13× slower). Exposed surface rankings agree closely; use `apbs`/`pbsa` when buried clefts with strong dielectric focusing matter. With `--rerank-each-step`, PB cost multiplies by the number of steps. |
| **Hardware platform** | `--platform auto` (`CUDA` → `OpenCL` → `CPU`) | `--platform CPU` (`-j auto` or `-j 1`) | GPU cuts 1-step HSA (`1N5U`, 585 aa) minimization to `33.3 s` (Apple M3 Pro `OpenCL`) or `42.0 s` (NVIDIA L40S `CUDA`) vs `456.7 s` (8-thread M3 Pro `CPU`). 16-thread vs 1-thread CPU is `6.7–6.9×` faster (`1UBQ`: `130.6 s` vs `870.2 s`). |
| **Minimization engine** | `openmm` (GPU or multi-thread CPU) | `sander` / `pmemd` (serial Amber CPU) | Native Amber GBn2 is single-threaded: 1 step on `1KF5` takes `93.3 s` (`sander`, vs `51.3 s` for all 11 steps on L40S `CUDA`); 1 step on `1UBQ` takes `65.4 s` (`pmemd`) / `73.2 s` (`sander`) vs `30.6 s` (OpenMM 16-core CPU) / `4.8 s` (M3 Pro GPU). |
| **Ranking cadence** | Planned upfront (`--no-rerank-each-step`) | `--rerank-each-step` (re-rank on each minimum) | Planned order repeats identically across CPUs/GPUs (`72/72` rotation/translation trials) and uses incremental `coulomb`. On `1UBQ`, planned vs per-step re-ranking gives Kendall `τ = 0.88` (`p = 5.3 × 10⁻⁶`, `100%` overlap at `75–100%`). |
| **Restraints** | `--restraint-atoms backbone` (`N/CA/C/O` + disulfides) | `--restraint-atoms heavy` (all unmodified crystal heavy atoms) | `heavy` keeps crystal pockets at `0.04–0.07 Å` heavy-atom RMSD (vs `0.32–0.37 Å` with `backbone`) and converges slightly faster (`1N5U`: `29.1 s` vs `33.3 s`). |
| **Force field** | `ff14SB` | `ff19SB` (with `24 × 24` backbone CMAP) | `ff19SB` preserves backbone CMAP across Amber, OpenMM, and GROMACS exports with ~10% runtime overhead (`1UBQ` 16-core CPU: `150.0 s` vs `135.7 s`). |

### Reference wall times across protein sizes

Measured with `openmm`, `coulomb`, `ff14SB`, `propka`, `--platform auto` (Apple
M3 Pro OpenCL GPU + multi-thread CPU):

| Protein | Residues | Atoms | Base + 1 step | Multi-step / full run | On-disk size |
|---|---:|---:|---|---|---|
| Crambin (`1CRN`) | 46 | 642 | `3.0 s` | `6.7 s` (all 4 sites) | `15.6 MiB` (full) |
| Ubiquitin (`1UBQ`) | 76 | 1,231 | `4.8 s` | `18.0 s` (all 12 sites) | `55.8 MiB` (full) |
| RNase A (`1KF5`) | 124 | 1,856 | `7.5 s` | `38.4 s` (11 sites, 3 formats) | `84.4 MiB` (full) |
| Lysozyme (`1AKI`) | 129 | 1,960 | `6.9 s` | `23.6 s` (all 10 sites) | `78.4 MiB` (full) |
| HSA (`1N5U`) | 585 | 9,228 | `33.3 s` (`29.1 s` `heavy`) | `98.0 s` (10 steps cat) / `10m 04s` (60 steps ani) | `102.1 MiB` (1 step) |
| IgG2a (`1IGT`) | 1,316 | 20,149 | `109.6 s` | — | `222.6 MiB` (1 step) |
| α-Hemolysin (`7AHL`) | 2,051 | 32,305 | `224.2 s` | — | `355.8 MiB` (1 step) |
| β-Galactosidase (`1DP0`) | 4,044 | 63,390 | `874.2 s` | — | `737.5 MiB` (1 step) |

## Custom experimental site order (`--site-order`)

When experimental modification priorities (for example from proteomics or mass
spectrometry) are available, pass `--site-order PATH` (or
`--cationize-site-order` / `--anionize-site-order` in `mix`). Three formats are
supported:

- **Plain-text list** (`#` comments ignored): `A:56`, `A:GLU60`, `A:585:terminal`
  (single-chain inputs may omit the chain).
- **Custom CSV:** `chain,residue[,residue_name][,group][,step]` (`group` is
  `side` or `terminal`).
- **Saved `SITE_ORDER.csv`** from a previous run for exact cross-machine replay.

All entries are validated against the protein topology before minimization
begins. If fewer sites are listed than requested, the listed sites run first and
the built-in ranking rule fills the remaining steps.

## Parameter libraries and validation

| Component | Cationization (`parameters/cationize/`) | Anionization (`parameters/anionize/`) | Mixed bivalent termini (`parameters/mixed/`) |
|---|---|---|---|
| **Bundled states** | **32** (Asp/Glu side + all 20 C-termini + `HID`/`HIP`/`CYX`/`CYM` + doubly modified C-term Asp/Glu) | **28** (Lys side/double + all 20 N-termini incl. `PRZ` + `HID`/`HIP`/`CYX`/`CYM`) | **3** (`ASM` N-term Asp, `GLM` N-term Glu, `LYM` C-term Lys; net `0 e`) |
| **RESP charges** | `HF/6-31G(d) Pop=MK` two-conformer (PCM-opt + gas ESP for `q = 0` zwitterions, RRMS `0.055–0.100`; charged median `0.028`) | `HF/6-31G(d) Pop=MK` two-conformer, median ESP RRMS `0.024` (`0.013–0.042`) | `HF/6-31G(d) Pop=MK` two-conformer (PCM-opt + gas ESP), RRMS `0.026–0.035` |
| **Custom alkyl-amide `CH₂` type** | **`JC`** (`cationize_torsions.frcmod`): `C–N–JC–CT` barrier `5.41` vs QM `5.26 kcal/mol` (RMSE `0.215 kcal/mol`) | **`ZC`** (`anionize_torsions.frcmod`): `CT–ZC–N–C` barrier `5.67` vs QM `5.63 kcal/mol` (RMSE `0.094 kcal/mol`) | Uses both **`JC`** and **`ZC`** cleanly together |
| **Cross-library safety** | `JC` and `ZC` verified unused across all 429 Amber 25 & OpenMM types; native `PRO`/`HYP` untouched | Same | Same |
| **Multi-FF & `tleap` checks** | **96/96** (`32 × 3` FFs) verified vac + GBn2 + Amber 25 `tleap` | **84/84** (`28 × 3` FFs) verified vac + GBn2 + Amber 25 `tleap` | **9/9** (`3 × 3` FFs) verified vac + GBn2 + Amber 25 `tleap` |

Full QM/RESP provenance, torsion benchmarks, and explicit-water dipeptide MD
validation live in [docs/PARAMETERS.md](docs/PARAMETERS.md).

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
- [Parameter Libraries, QM Torsions & Validation](docs/PARAMETERS.md)
- [Custom Parameters & Re-Parameterization Guide](docs/CUSTOM_PARAMETERS.md)
- [Bundled parameters directory overview](parameters/README.md)
- [HSA example configs](examples/HSA/README.md)

## Citation & License

Citation metadata: [CITATION.cff](CITATION.cff). See [CHANGELOG.md](CHANGELOG.md)
and [CONTRIBUTING.md](CONTRIBUTING.md).

Developed within the **NanoBio Interface Lab** at the Department of Chemistry
"Giacomo Ciamician," Alma Mater Studiorum – University of Bologna, and the
Preclinical & Translational Research in Oncology lab (PRO), IRCCS Azienda
Ospedaliero–Universitaria di Bologna.

Licensed under the **Apache License, Version 2.0** ([LICENSE](LICENSE)).
Third-party software and reference force fields retain their original terms and
attribution.
