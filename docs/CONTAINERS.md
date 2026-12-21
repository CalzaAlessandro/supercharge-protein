# Containers (Docker & Apptainer / Singularity HPC)

`supercharge-protein` ships reproducible container definitions for running
cationization, anionization, and mixed supercharging with no compiler setup and
no host `PYTHONPATH` or HPC module conflicts.

## Contents

- [1. Docker (workstations & cloud)](#1-docker-workstations--cloud)
- [2. Apptainer / Singularity (HPC clusters, single `.sif` image)](#2-apptainer--singularity-hpc-clusters-single-sif-image)

## 1. Docker (workstations & cloud)

The multi-target [`Dockerfile`](../Dockerfile) defines two targets:

- `core`: OpenMM, PDBFixer, PROPKA, ParmEd, and all 63 bundled RESP templates
  (`32` cationization + `28` anionization + `3` mixed bivalent terminal states
  `ASM`/`GLM`/`LYM` with `JC` and `ZC` torsion parameters).
- `full`: everything in `core`, plus APBS, AmberTools (`sander`, `pbsa`,
  `tleap`), and RDKit.

```sh
# Build the core CPU bundle
docker build --target core -t supercharge-protein:core .

# Build the complete bundle (+ APBS, AmberTools, RDKit)
docker build --target full -t supercharge-protein:full .

# Build the complete bundle with NVIDIA CUDA 12 GPU support
docker build --target full --build-arg CUDA_VERSION=12.6 -t supercharge-protein:cuda .
```

### Run with Docker

Mount your working directory to `/work` (on Linux, pass `--user "$(id -u):$(id -g)"`
so files written inside `/work` are owned by your host user rather than the
container's `micromamba` UID):

```sh
# Verify environment, GPUs, and all 63 templates
docker run --rm supercharge-protein:full doctor

# Cationize a prepared PDB using APBS ranking
docker run --rm -v "$PWD:/work" supercharge-protein:full \
  cationize -i prepared/protein.pdb -o hsa_cat --solver apbs -f amber openmm gromacs

# Anionize a prepared PDB on an NVIDIA GPU
docker run --rm --gpus all -v "$PWD:/work" supercharge-protein:cuda \
  anionize -i prepared/protein.pdb -o hsa_ani -f amber openmm gromacs

# Mixed supercharging (25% cationized + 25% anionized, alternating from cationize)
docker run --rm --gpus all -v "$PWD:/work" supercharge-protein:cuda \
  mix -i prepared/protein.pdb -o hsa_mix \
  --cationize 25 --anionize 25 --order alternate --start-with cationize \
  -f amber openmm gromacs
```

## 2. Apptainer / Singularity (HPC clusters, single `.sif` image)

[`apptainer.def`](../apptainer.def) builds a single portable `.sif` image
containing `supercharge-protein`, `cationize-protein`, `anionize-protein`,
OpenMM, PDBFixer, PROPKA, ParmEd, APBS, AmberTools, RDKit, and all 63 templates.
`PYTHONPATH` is cleared inside the container so cluster Amber or Python modules
cannot shadow ParmEd or OpenMM.

### Build the `.sif` image

From the repository root on a machine with Apptainer (`--fakeroot` or root):

```sh
apptainer build --fakeroot supercharge-protein.sif apptainer.def
```

Alternatively, pull a pushed Docker image directly on the cluster without root
privileges:

```sh
apptainer pull supercharge-protein.sif docker://ghcr.io/<owner>/supercharge-protein:full
```

### Run on an HPC cluster

```sh
# CPU verification and APBS cationization
apptainer run supercharge-protein.sif doctor
apptainer run supercharge-protein.sif cationize \
  -i prepared/protein.pdb -o hsa_cat --solver apbs -f amber

# NVIDIA GPU run (--nv binds the host CUDA driver cleanly)
apptainer run --nv supercharge-protein.sif anionize \
  -i prepared/protein.pdb -o hsa_ani --platform CUDA -j 1 -f amber openmm gromacs

# Mixed run on GPU
apptainer run --nv supercharge-protein.sif mix \
  -i prepared/protein.pdb -o hsa_mix --cationize 25 --anionize 25 \
  --platform CUDA -j 1 -f amber

# Legacy drop-in aliases work via exec
apptainer exec --nv supercharge-protein.sif cationize-protein --help
apptainer exec --nv supercharge-protein.sif anionize-protein --help
```

### Minimal Slurm job template

```bash
#!/bin/bash
#SBATCH --job-name=supercharge_hsa
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00

apptainer run --nv /path/to/supercharge-protein.sif mix \
  -i prepared/protein.pdb \
  -o hsa_mix_25_25 \
  --cationize 25 --anionize 25 \
  --order alternate --start-with cationize \
  -f amber openmm gromacs \
  --platform CUDA -j 1
```
