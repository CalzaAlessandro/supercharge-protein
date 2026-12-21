# syntax=docker/dockerfile:1.7
# Ready-to-use container for supercharge-protein (cationization + anionization).
#
# Build examples:
#   # Core CPU image (OpenMM, PDBFixer, PROPKA, ParmEd, both RESP libraries):
#   docker build --target core -t supercharge-protein:core .
#
#   # Full bundle (+ APBS, AmberTools sander/pbsa/tleap, RDKit):
#   docker build --target full -t supercharge-protein:full .
#
#   # Full bundle with CUDA 12 support for NVIDIA GPUs:
#   docker build --target full --build-arg CUDA_VERSION=12.6 -t supercharge-protein:cuda .

FROM mambaorg/micromamba:2.0 AS base

ARG CUDA_VERSION=""
USER root
RUN apt-get update && apt-get install -y --no-install-recommends ca-certificates && rm -rf /var/lib/apt/lists/*
USER $MAMBA_USER

WORKDIR /opt/supercharge-protein

FROM base AS core
RUN if [ -n "$CUDA_VERSION" ]; then \
      CONDA_OVERRIDE_CUDA="${CUDA_VERSION}" micromamba install -y -n base -c conda-forge --strict-channel-priority \
        python=3.12 "numpy>=1.26" "scipy>=1.11" "openmm>=8.6,<8.7" "cuda-version=${CUDA_VERSION}" \
        "pdbfixer>=1.12,<2" "parmed>=4.3" "propka>=3.5,<4" pip; \
    else \
      micromamba install -y -n base -c conda-forge --strict-channel-priority \
        python=3.12 "numpy>=1.26" "scipy>=1.11" "openmm>=8.6,<8.7" \
        "pdbfixer>=1.12,<2" "parmed>=4.3" "propka>=3.5,<4" pip; \
    fi && micromamba clean --all --yes

COPY --chown=$MAMBA_USER:$MAMBA_USER pyproject.toml README.md LICENSE CITATION.cff ./
COPY --chown=$MAMBA_USER:$MAMBA_USER src ./src
COPY --chown=$MAMBA_USER:$MAMBA_USER parameters ./parameters
COPY --chown=$MAMBA_USER:$MAMBA_USER config ./config

RUN micromamba run -n base pip install --no-cache-dir --no-deps .
WORKDIR /work
RUN micromamba run -n base supercharge-protein doctor

ENTRYPOINT ["/usr/local/bin/_entrypoint.sh", "supercharge-protein"]
CMD ["--help"]

FROM base AS full
ENV AMBERHOME=/opt/conda
RUN if [ -n "$CUDA_VERSION" ]; then \
      CONDA_OVERRIDE_CUDA="${CUDA_VERSION}" micromamba install -y -n base -c conda-forge --strict-channel-priority \
        python=3.12 "numpy>=1.26" "scipy>=1.11" "openmm>=8.6,<8.7" "cuda-version=${CUDA_VERSION}" \
        "pdbfixer>=1.12,<2" "parmed>=4.3" "propka>=3.5,<4" apbs ambertools rdkit pip; \
    else \
      micromamba install -y -n base -c conda-forge --strict-channel-priority \
        python=3.12 "numpy>=1.26" "scipy>=1.11" "openmm>=8.6,<8.7" \
        "pdbfixer>=1.12,<2" "parmed>=4.3" "propka>=3.5,<4" apbs ambertools rdkit pip; \
    fi && micromamba clean --all --yes

COPY --chown=$MAMBA_USER:$MAMBA_USER pyproject.toml README.md LICENSE CITATION.cff ./
COPY --chown=$MAMBA_USER:$MAMBA_USER src ./src
COPY --chown=$MAMBA_USER:$MAMBA_USER parameters ./parameters
COPY --chown=$MAMBA_USER:$MAMBA_USER config ./config

RUN micromamba run -n base pip install --no-cache-dir --no-deps .
WORKDIR /work
RUN micromamba run -n base supercharge-protein doctor

ENTRYPOINT ["/usr/local/bin/_entrypoint.sh", "supercharge-protein"]
CMD ["--help"]
