# Changelog

## Contents

- [1.0.0 (2026-12-13)](#100-2026-12-13)

## 1.0.0 (2026-12-13)

- Initial unified release combining `cationize-protein v1.2.0` (`32` RESP
  templates + `JC` torsion frcmod) and `anionize-protein v1.0.0` (`28` RESP
  templates + `ZC` torsion frcmod) on one shared Python core, plus `3` newly
  parameterized mixed bivalent terminal templates (`ASM`, `GLM`, `LYM`, net
  charge `0 e`) for 63 validated templates verified across 189/189
  template × force-field pairs (`ff14SB`, `ff19SB` with CMAP, `ff99SBildn`) and
  Amber 25 `tleap`.
- Added unified `supercharge-protein` CLI (`fetch`, `model`, `check`, `prepare`,
  `cationize`, `anionize`, `mix`, `pack-library`, `doctor`) with consistent
  short/long flags (`-i`, `-o`, `-p`, `-f`, `-c`, `-j`, `-v`) and drop-in
  backward-compatible `cationize-protein` and `anionize-protein` console aliases.
- Added mixed ampholytic supercharging (`supercharge-protein mix`) supporting
  `--order alternate` (with `--start-with cationize|anionize`),
  `cationize-first`, and `anionize-first`, simultaneous PROPKA locking of
  introduced `N31` (`+1`) and `OCO` (`−1`) groups, full TOML config support,
  and explicit wet-lab/order-dependence caveats.
- Added ready-to-use Conda (`environment.yml`, `environment-full.yml`),
  multi-target Docker (`Dockerfile` CPU/CUDA 12), and HPC Apptainer/Singularity
  (`apptainer.def`) recipes.
