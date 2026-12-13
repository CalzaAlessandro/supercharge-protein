# Performance, Scaling & Solver Trade-offs

Default runs pair OpenMM GBn2 (`--platform auto`, `-j auto`) with analytical
screened-Coulomb ranking (`--solver coulomb`, cationization) or
solvent-accessible volume ranking (`accessible-volume-v1`, anionization).

## Contents

- [Solver, hardware, and workflow trade-offs](#solver-hardware-and-workflow-trade-offs)
- [Reference wall times across protein sizes](#reference-wall-times-across-protein-sizes)

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="images/scaling_dark.png">
  <img src="images/scaling.png" width="100%" alt="Three-panel scaling chart: log-log wall time from 1CRN (46 aa) to 1DP0 (4,044 aa), solver planning cost on 1AKI (coulomb 0.96 s vs apbs 8.4 s and pbsa 12.3 s), and HSA 1N5U 1-step minimization across OpenCL GPU (33.3 s), CUDA L40S (42.0 s), and 8-thread CPU (456.7 s)">
</picture>

## Solver, hardware, and workflow trade-offs

| Choice | Fast default | Alternative | Measured trade-off |
|---|---|---|---|
| Solver | `coulomb` (built-in) | `apbs` / `pbsa` (3D PB) | `1AKI` planning: `0.96 s` vs `8.4 s` (`apbs`, 9×) / `12.3 s` (`pbsa`, 13×) |
| Platform | `--platform auto` (GPU) | `--platform CPU` | `1N5U` 1 step: `33.3–42.0 s` (GPU) vs `456.7 s` (8-core CPU) |
| Engine | `openmm` (GPU/multi-CPU) | `sander` / `pmemd` (1 CPU) | `1UBQ` 1 step: `4.8 s` (GPU) / `30.6 s` (CPU) vs `65–73 s` (Amber) |
| Ranking | Planned upfront | `--rerank-each-step` | Planned repeats identically (`72/72`); `1UBQ` Kendall `τ = 0.88` |
| Restraints | `backbone` (MD) | `heavy` (docking) / `none` | `heavy` RMSD `0.04–0.07 Å` (vs `0.32–0.37 Å`), slightly faster |
| Force field | `ff14SB` | `ff19SB` (CMAP) | `ff19SB` adds backbone CMAP at ~10% cost (`1UBQ`: `150` vs `136 s`) |

On 129-aa lysozyme (`1AKI`, 16-core CPU), `coulomb` uses `250 MiB` RSS vs
`576 MiB` for `apbs`. Exposed surface rankings agree closely across solvers;
use `apbs`/`pbsa` (`ε_in = 2.0`, `ε_out = 78.5`) when buried clefts with
strong dielectric focusing matter. With `--rerank-each-step`, Poisson–Boltzmann
cost multiplies by the number of steps. On CPU, 16 threads run `6.7–6.9×` faster
than 1 thread (`1UBQ`: `130.6 s` vs `870.2 s`).

## Reference wall times across protein sizes

Measured with `openmm`, `coulomb`, `ff14SB`, `propka`, `--platform auto`
(Apple M3 Pro OpenCL GPU + multi-thread CPU):

| Protein | Residues | Atoms | Base + 1 step | Multi-step / full run | On-disk size |
|---|---:|---:|---|---|---|
| Crambin (`1CRN`) | 46 | 642 | `3.0 s` | `6.7 s` (all 4 sites) | `15.6 MiB` (full) |
| Ubiquitin (`1UBQ`) | 76 | 1,231 | `4.8 s` | `18.0 s` (all 12 sites) | `55.8 MiB` (full) |
| RNase A (`1KF5`) | 124 | 1,856 | `7.5 s` | `38.4 s` (11 sites, 3 fmts) | `84.4 MiB` (full) |
| Lysozyme (`1AKI`) | 129 | 1,960 | `6.9 s` | `23.6 s` (all 10 sites) | `78.4 MiB` (full) |
| Hemoglobin (`1A3N`) | 572 | 8,988 | `33.9 s` | n/a | `94.9 MiB` (1 step) |
| HSA (`1N5U`) | 585 | 9,228 | `33.3 s` | `98.0 s` (10 cat) / `10m 04s` (60 ani) | `102.1 MiB` (1 step) |
| IgG2a (`1IGT`) | 1,316 | 20,149 | `109.6 s` | n/a | `222.6 MiB` (1 step) |
| α-Hemolysin (`7AHL`) | 2,051 | 32,305 | `224.2 s` | n/a | `355.8 MiB` (1 step) |
| β-Galactosidase (`1DP0`) | 4,044 | 63,390 | `874.2 s` | n/a | `737.5 MiB` (1 step) |
