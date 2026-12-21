# Installation

`supercharge-protein` supports Python 3.11–3.14 (3.12 recommended) on macOS and
Linux. Every installation bundles the full Python runtime (OpenMM, PDBFixer,
PROPKA, ParmEd, NumPy, SciPy), all 63 validated RESP residue templates (`32`
cationization + `28` anionization + `3` mixed bivalent terminal states
`ASM`/`GLM`/`LYM` with `JC` and `ZC` torsion libraries), and three CLI
entrypoints: `supercharge-protein`, `cationize-protein`, and `anionize-protein`.

## Contents

- [1. Python (`pip` / `uv`)](#1-python-pip--uv)
- [2. Conda / Mamba (zero compiler, ready to use)](#2-conda--mamba-zero-compiler-ready-to-use)
- [3. Containers (Docker & Apptainer HPC `.sif`)](#3-containers-docker--apptainer-hpc-sif)
- [4. Optional external software](#4-optional-external-software)

## 1. Python (`pip` / `uv`)

The default installation runs directly out of the box with no C++ compiler and
no external binaries:

```sh
python3.12 -m venv .venv          # or: uv venv --seed -p 3.12
source .venv/bin/activate
pip install git+https://github.com/CalzaAlessandro/supercharge-protein.git@v1.0.0

# Linux with an NVIDIA CUDA 12 GPU (plain PyPI openmm ships CPU/Reference only):
pip install "supercharge-protein[cuda] @ git+https://github.com/CalzaAlessandro/supercharge-protein.git@v1.0.0"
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

- On macOS `python.org` installers, if `supercharge-protein fetch` reports
  `CERTIFICATE_VERIFY_FAILED`, run `Install Certificates.command` once or set
  `SSL_CERT_FILE=/etc/ssl/cert.pem`.
- On shared HPC clusters where system modules export `PYTHONPATH` (for example
  Amber or system Python modules), run `unset PYTHONPATH` before invoking
  `supercharge-protein` so host packages do not shadow ParmEd or OpenMM.
- Python 3.15 is currently excluded due to upstream OpenMM / PDBFixer
  compatibility.

## 2. Conda / Mamba (zero compiler, ready to use)

Binary packages from `conda-forge` plus `supercharge-protein` from GitHub:

```sh
# Core runtime (OpenMM, PDBFixer, PROPKA, ParmEd, all 63 templates)
mamba env create -f https://raw.githubusercontent.com/CalzaAlessandro/supercharge-protein/v1.0.0/environment.yml
conda activate supercharge-protein
supercharge-protein doctor

# Complete bundle (+ APBS, AmberTools sander/pbsa/tleap, and RDKit)
mamba env create -f https://raw.githubusercontent.com/CalzaAlessandro/supercharge-protein/v1.0.0/environment-full.yml
conda activate supercharge-protein-full
supercharge-protein doctor
```

## 3. Containers (Docker & Apptainer HPC `.sif`)

See [CONTAINERS.md](CONTAINERS.md) for reproducible CPU, CUDA 12, and HPC
Apptainer/Singularity `.sif` builds that clear host `PYTHONPATH` inside the
container environment.

## 4. Optional external software

None of the tools below are required for default `cationize`, `anionize`, or
`mix` runs. `supercharge-protein doctor` reports which optional binaries are
detected on `PATH`.

| Program | Used by | Where to get it |
|---|---|---|
| APBS (`apbs`) | `--solver apbs` | `environment-full.yml`, Docker `full`, `apptainer.def`, `install.py --with-apbs` |
| AmberTools (`pbsa`, `sander`, `pmemd`, `tleap`) | `--solver pbsa`, `--engine amber` | `environment-full.yml`, Docker `full`, `apptainer.def` |
| GROMACS (`gmx`) | Running exported `.top`/`.gro` | System/Conda (not required for export; needs CMAP for `ff19SB`) |
| MODELLER | `model --method modeller` | Separate licensed Python (`SUPERCHARGE_MODELLER_PYTHON` or `--python`) |
| ESMFold2 | `model --method esmfold` | Separate PyTorch/Transformers Python (`SUPERCHARGE_ESMFOLD_PYTHON`) |
| RDKit | Offline template refitting | `pip install '.[parameterization]'` (+ Gaussian 16 / ORCA 6 / AmberTools) |

Notes:
- Override binary paths via `--apbs`, `--pbsa`, or `--engine-executable`.
  Linear PBSA ICCG (`--no-pbsa-nonlinear`) is the default; `--pbsa-nonlinear`
  remains unqualified on large proteins.
- Legacy `CATIONIZE_*` and `ANIONIZE_*` interpreter variables remain supported
  as fallbacks when `SUPERCHARGE_*` is unset.
