# Installation

`supercharge-protein` supports Python 3.11–3.14 (3.12 recommended) on macOS and
Linux. Every installation bundles the full Python runtime (OpenMM, PDBFixer,
PROPKA, ParmEd, NumPy, SciPy), all **63 validated RESP residue templates** (`32`
cationization + `28` anionization + `3` mixed bivalent terminal states
`ASM`/`GLM`/`LYM` with `JC` and `ZC` torsion libraries), and three CLI
entrypoints: `supercharge-protein`, `cationize-protein`, and `anionize-protein`.

## 1. Python (`pip` / `uv`)

The default installation runs directly out of the box with no C++ compiler and
no external binaries:

```sh
python3.12 -m venv .venv          # or: uv venv --seed -p 3.12
source .venv/bin/activate
pip install git+https://github.com/CalzaAlessandro/supercharge-protein.git

# Linux with an NVIDIA CUDA 12 GPU (plain PyPI openmm ships CPU/Reference only):
pip install "supercharge-protein[cuda] @ git+https://github.com/CalzaAlessandro/supercharge-protein.git"
supercharge-protein doctor
```

From a local clone (or for editable development):

```sh
git clone https://github.com/CalzaAlessandro/supercharge-protein.git
cd supercharge-protein
pip install -e .
```

To bootstrap a fresh `.venv` and optionally fetch the pinned APBS `3.4.1` binary
into `.tools/apbs` (x86_64 Linux/macOS):

```sh
python3 install.py --with-apbs
source .venv/bin/activate
supercharge-protein doctor
```

### Environment notes

- **macOS `python.org` installers:** if `supercharge-protein fetch` reports
  `CERTIFICATE_VERIFY_FAILED`, run `Install Certificates.command` once or set
  `SSL_CERT_FILE=/etc/ssl/cert.pem`.
- **Shared HPC clusters:** if system modules export `PYTHONPATH` (for example
  Amber or system Python modules), run `unset PYTHONPATH` before invoking
  `supercharge-protein` so host packages do not shadow ParmEd or OpenMM.
- **Python 3.15:** currently excluded due to upstream OpenMM / PDBFixer
  compatibility.

## 2. Conda / Mamba (zero compiler, ready to use)

Binary packages from `conda-forge` plus `supercharge-protein` from GitHub:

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

## 3. Containers (Docker & Apptainer HPC `.sif`)

See [CONTAINERS.md](CONTAINERS.md) for reproducible CPU, CUDA 12, and HPC
Apptainer/Singularity `.sif` builds with `PYTHONPATH` automatically isolated.

## 4. Optional external software

None of the tools below are required for default `cationize`, `anionize`, or
`mix` runs. `supercharge-protein doctor` reports which optional binaries are
detected on `PATH`.

| Program | Used by | Notes |
|---|---|---|
| **APBS (`apbs`)** | `cationize`/`mix --solver apbs` | Nonlinear/linear Poisson–Boltzmann ranking (`ε_in = 2.0`, `ε_out = 78.5`). Bundled in `environment-full.yml`, `Dockerfile --target full`, `apptainer.def`, and `install.py --with-apbs`. Override path with `--apbs`. |
| **AmberTools (`pbsa`, `sander`, `pmemd`, `tleap`)** | `--solver pbsa`, `--engine amber\|sander\|pmemd`, or rebuilding exported Amber topologies | Bundled in `environment-full.yml`, `Dockerfile --target full`, and `apptainer.def`. Override paths with `--pbsa` or `--engine-executable`. Note: `--pbsa-nonlinear` is slower and remains unqualified on large proteins; linear ICCG (`--no-pbsa-nonlinear`) is the default. |
| **GROMACS (`gmx`)** | Running exported `.top`/`.gro`/`.itp` topologies | Not needed to generate or round-trip validate GROMACS exports. Use a CMAP-capable GROMACS release when running `ff19SB` exports. |
| **MODELLER** | `model --method modeller` | Optional template-based loop/missing-residue modeling before `prepare`. Install in a separate Python interpreter if desired and point `SUPERCHARGE_MODELLER_PYTHON` (or `--python`) to it. Requires a valid academic/commercial MODELLER license. |
| **ESMFold2** | `model --method esmfold` | Optional single-sequence modeling before `prepare` (`--esmfold-model fast\|full`, `--device auto\|cpu\|cuda`). Point `SUPERCHARGE_ESMFOLD_PYTHON` (or `--python`) to its PyTorch/Transformers environment. |
| **RDKit (`pip install '.[parameterization]'`)** | Developing custom residue templates offline | Only needed if refitting or extending custom parameter libraries alongside Gaussian 16 and AmberTools (`resp`, `respgen`, `espgen`, `antechamber`, `tleap`). |

Legacy environment variables `CATIONIZE_MODELLER_PYTHON`,
`ANIONIZE_MODELLER_PYTHON`, `CATIONIZE_ESMFOLD_PYTHON`, and
`ANIONIZE_ESMFOLD_PYTHON` remain recognized as fallbacks when
`SUPERCHARGE_*` is unset.
