# Installation

`supercharge-protein` supports Python 3.11–3.14 (3.12 recommended) on macOS and
Linux. Every installation includes the full Python runtime (OpenMM, PDBFixer,
PROPKA, ParmEd), **both** bundled RESP libraries (`32` cationization + `28`
anionization templates with `JC` and `ZC` torsion parameters), and three CLI
entrypoints: `supercharge-protein`, `cationize-protein`, and `anionize-protein`.

## 1. Python (`pip` / `uv`)

```sh
python3.12 -m venv .venv
source .venv/bin/activate
pip install git+https://github.com/CalzaAlessandro/supercharge-protein.git

# Linux with NVIDIA CUDA 12 GPU:
pip install "supercharge-protein[cuda] @ git+https://github.com/CalzaAlessandro/supercharge-protein.git"
supercharge-protein doctor
```

Or bootstrap a local checkout with `install.py` (`--with-apbs` also installs the
pinned APBS 3.4.1 binary into `.tools/apbs` on x86_64 Linux/macOS):

```sh
python3 install.py --with-apbs
source .venv/bin/activate
supercharge-protein doctor
```

On shared HPC clusters where modules set `PYTHONPATH`, run `unset PYTHONPATH`
before launching `supercharge-protein`.

## 2. Conda / Mamba (zero compiler, ready to use)

```sh
# Core runtime (OpenMM, PDBFixer, PROPKA, ParmEd, all 60 templates)
mamba env create -f https://raw.githubusercontent.com/CalzaAlessandro/supercharge-protein/main/environment.yml
conda activate supercharge-protein
supercharge-protein doctor

# Complete bundle (+ APBS, AmberTools sander/pbsa/tleap, RDKit)
mamba env create -f https://raw.githubusercontent.com/CalzaAlessandro/supercharge-protein/main/environment-full.yml
conda activate supercharge-protein-full
supercharge-protein doctor
```

## 3. Containers (Docker & Apptainer HPC `.sif`)

See [CONTAINERS.md](CONTAINERS.md) for ready-to-use CPU, CUDA 12, and HPC
Apptainer/Singularity `.sif` recipes.

## Optional external programs

- **APBS / AmberTools `pbsa`:** optional nonlinear/linear Poisson–Boltzmann
  ranking for `cationize --solver apbs|pbsa` (included in `environment-full.yml`,
  `Dockerfile --target full`, and `apptainer.def`).
- **Amber `sander` / `pmemd`:** optional serial Amber minimization (`--engine amber`).
- **GROMACS `gmx`:** running exported `.top`/`.gro` files (exports work without GROMACS).
- **MODELLER / ESMFold2:** optional missing-loop modeling (`model --method modeller|esmfold`),
  pointing `SUPERCHARGE_MODELLER_PYTHON` / `SUPERCHARGE_ESMFOLD_PYTHON` to their
  separate Python interpreters (`CATIONIZE_*` and `ANIONIZE_*` env vars are also
  recognized as fallbacks).
