# Containers (Docker & Apptainer / Singularity HPC)

`supercharge-protein` ships reproducible container definitions so you can run
both **cationization** and **anionization** with zero compiler setup and zero
`PYTHONPATH` / HPC module conflicts.

## 1. Docker (workstations & cloud)

The multi-target [`Dockerfile`](../Dockerfile) provides two targets:

- `core`: OpenMM, PDBFixer, PROPKA, ParmEd, and all 60 bundled RESP templates
  (32 cationization + 28 anionization).
- `full`: everything in `core`, plus **APBS**, **AmberTools** (`sander`,
  `pbsa`, `tleap`), and **RDKit**.

```sh
# Build the core CPU bundle
docker build --target core -t supercharge-protein:core .

# Build the complete bundle (+ APBS, AmberTools, RDKit)
docker build --target full -t supercharge-protein:full .

# Build the complete bundle with NVIDIA CUDA 12 GPU support
docker build --target full --build-arg CUDA_VERSION=12.6 -t supercharge-protein:cuda .
```

### Run with Docker

Mount your working directory to `/work`:

```sh
# Verify environment and libraries
docker run --rm supercharge-protein:full doctor

# Cationize a prepared PDB (CPU or APBS/PBSA)
docker run --rm -v "$PWD:/work" supercharge-protein:full \
  cationize --pdb prepared/protein.pdb --output hsa_cat --solver apbs --formats amber openmm gromacs

# Anionize a prepared PDB on an NVIDIA GPU
docker run --rm --gpus all -v "$PWD:/work" supercharge-protein:cuda \
  anionize --pdb prepared/protein.pdb --output hsa_ani --formats amber openmm gromacs
```

## 2. Apptainer / Singularity (HPC clusters — single `.sif` bundle)

[`apptainer.def`](../apptainer.def) builds a single portable `.sif` image
containing `supercharge-protein`, `cationize-protein`, `anionize-protein`,
OpenMM, PDBFixer, PROPKA, ParmEd, APBS, AmberTools, and RDKit, with
`PYTHONPATH` automatically cleared inside the container so cluster Amber/Python
modules never shadow ParmEd.

### Build the `.sif` image

On a machine with Apptainer (with `--fakeroot` or root) from the repository root:

```sh
apptainer build --fakeroot supercharge-protein.sif apptainer.def
```

Alternatively, build the Docker image locally (or push to a registry such as
`ghcr.io`) and convert it directly on the cluster without root privileges:

```sh
apptainer pull supercharge-protein.sif docker://ghcr.io/calzaalessandro/supercharge-protein:full
```

### Run on an HPC cluster (Slurm)

```sh
# CPU run
apptainer run supercharge-protein.sif doctor
apptainer run supercharge-protein.sif cationize \
  --pdb prepared/protein.pdb --output hsa_cat --solver apbs --formats amber

# NVIDIA GPU run (--nv binds the host CUDA driver cleanly)
apptainer run --nv supercharge-protein.sif anionize \
  --pdb prepared/protein.pdb --output hsa_ani --platform CUDA --formats amber

# Drop-in legacy aliases work inside the container via exec:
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

apptainer run --nv /path/to/supercharge-protein.sif anionize \
  --pdb prepared/protein.pdb \
  --output hsa_anionized \
  --formats amber openmm gromacs \
  --platform CUDA --threads 1
```
