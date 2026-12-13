# Changelog

## 1.0.0 — 2026-12-13

- Initial unified release combining `cationize-protein v1.2.0` (32 RESP
  templates + `JC` torsion frcmod) and `anionize-protein v1.0.0` (28 RESP
  templates + `ZC` torsion frcmod) on one shared Python core.
- Added unified `supercharge-protein` CLI (`cationize`, `anionize`, `run --mode`,
  `fetch`, `prepare`, `check`, `model`, `doctor`, `parameterize`) plus drop-in
  `cationize-protein` and `anionize-protein` console script aliases.
- Added ready-to-use Conda (`environment.yml`, `environment-full.yml`),
  multi-target Docker (`Dockerfile` CPU/CUDA), and HPC Apptainer/Singularity
  (`apptainer.def`) bundles.
