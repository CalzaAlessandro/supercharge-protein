# Methods, Ranking Rules & Scientific Caveats

Reference description of the chemical model, site-ranking rules, energy
minimization protocol, PROPKA protonation checks, and scientific caveats of
mixed supercharging.

## Contents

- [1. Chemical modifications](#1-chemical-modifications)
- [2. Progressive site ranking](#2-progressive-site-ranking)
- [3. Grafting, steric search, and minimization](#3-grafting-steric-search-and-minimization)
- [4. Protonation checks and force-field transfer](#4-protonation-checks-and-force-field-transfer)
- [5. Mixed supercharging (`mix`): scientific caveats](#5-mixed-supercharging-mix-scientific-caveats)

## 1. Chemical modifications

| Mode | Target group | Product | Shift / site |
|---|---|---|---:|
| Cationize | `Asp`/`Glu` + C-term `−COO⁻` | `−C(=O)−NH−(CH₂)₂−NH₃⁺` (`+1` fixed) | `+2 e` |
| Anionize | `Lys` + N-term `−NH₃⁺` (`Pro` `−NH₂⁺−`) | `−NH−C(=O)−(CH₂)₂−COO⁻` (`−1` fixed) | `−2 e` |
| Mixed termini | N-term `Asp`/`Glu`, C-term `Lys` | `ASM`, `GLM`, `LYM` (`JC` + `ZC`) | `0 e` net |

All native disulfide bridges (`CYX` `SG–SG`), chain breaks, insertion codes, and
non-target side chains remain chemically intact.

## 2. Progressive site ranking

### Cationization (`accessible-boltzmann-v1`)

At each ranking evaluation, candidate carboxylates are sampled on a
orientation-independent 3D lattice (`--sampling-spacing 1.0 Å`) inside a
`5.0 Å` sphere (`--sphere-radius`) around the carboxyl oxygens, keeping points
accessible to a cationic probe (`--probe-radius 1.369 Å`). Each site is scored
by the Boltzmann-weighted electrostatic potential over its accessible points at
`298.0 K` (`--temperature`), and the **most negative** site is modified next.
Sites with zero accessible probe points fall back deterministically to the
deepest available local electrostatic potential (buried-site fallback).

Three electrostatic potential models are supported (`--solver`). `coulomb`
(default) uses an analytical Debye–Hückel screened Coulomb potential
(`ε = 78.5`, `I = 0.15 M`) with incremental potential updates during upfront
planning, requiring no external binaries and minimal memory. `apbs` runs a 3D
nonlinear/linear Poisson–Boltzmann finite-difference solver with an explicit
solute/solvent dielectric boundary (`ε_in = 2.0`, `ε_out = 78.5`, Stern radius
`2.0 Å`, fine grid `≤ 0.75 Å`), giving higher fidelity in buried clefts and
cavities with strong dielectric focusing at roughly `9×` higher planning cost.
`pbsa` runs the AmberTools linear ICCG Poisson–Boltzmann solver (`ε_in = 2.0`,
`ε_out = 78.5`), roughly `13×` slower than `coulomb` on lysozyme (`1AKI`).
Nonlinear PBSA (`--pbsa-nonlinear`) is available as an opt-in flag but remains
unqualified on large proteins due to solver runtime.

### Anionization (`accessible-volume-v1`)

Candidate amines (lysine `NZ` and N-terminal `N`) are sampled on an
orientation-independent lattice (`1.0 Å` spacing inside a `5.0 Å` sphere around
the amine nitrogen, water-like probe radius `1.4 Å`). The site with the
**largest solvent-accessible volume** is modified next, reflecting steric
accessibility to neutral succinic anhydride rather than purely electrostatic
attraction. Zero-accessibility buried amines fall back deterministically by
nearest solvent clearance.

### Rotational invariance and planned vs per-step ranking

Across `8` random rigid-body rotations and translations of `9` test proteins
(`46` to `2,051` residues, `3` to `266` sites), upfront planning produced
identical site orders in `72/72` trials (largest score drift `6 × 10⁻¹² kBT`).

In planned-order mode (default, `--no-rerank-each-step`), the full site
sequence is determined on the input structure (updating grafted charges
incrementally between steps in `coulomb`), guaranteeing exact repeatability
across CPUs and GPUs. On ubiquitin (`1UBQ`), planned vs per-step re-ranking
gives Kendall `τ = 0.88` (`p = 5.3 × 10⁻⁶`, `100%` set overlap at `75–100%`).

With `--rerank-each-step`, remaining sites are re-evaluated on the minimized
structure after each substitution. Because multi-threaded CPU and GPU
minimizers can produce sub-angstrom trajectory differences between launches,
nearly tied sites can swap order; save and replay `SITE_ORDER.csv` when exact
cross-machine replay is required under `--rerank-each-step`.

Neither `accessible-boltzmann-v1` nor `accessible-volume-v1` contains
parameters fitted to experimental site-specific kinetics. Supply `--site-order`
whenever proteomics or MS modification orders are known.

## 3. Grafting, steric search, and minimization

1. Template grafting and rotamer search: the selected residue is replaced by
   its context-matched RESP template (`internal`, `n_terminal`, `c_terminal`,
   or bivalent terminal). A deterministic 60° beam search (`--beam-width 8`,
   tie-broken to 9 significant digits) selects a low-clash arm conformation
   before minimization.
2. Implicit-solvent minimization: by default, OpenMM minimizes the structure in
   GBn2 implicit solvent (`--engine openmm`, `--platform auto`, `-j auto`) with
   harmonic positional restraints (`--restraint-k 10.0 kcal/(mol Å²)`) on
   either `backbone` (default: native `N`, `CA`, `C`, `O`, and disulfide `CYX`
   atoms, suited to MD starting structures), `heavy` (all unmodified native
   crystal heavy atoms, anchoring binding pockets at `0.04–0.07 Å` heavy-atom
   RMSD vs `0.32–0.37 Å` with `backbone` for docking), or `none` (unrestrained
   GBn2 minimization, ignoring `restraint_k`).
3. Convergence safeguards: OpenMM's component-RMS force tolerance is scaled by
   `1/√3` from the public vector-norm `--min-tolerance` (`0.1 kcal/(mol Å)`).
   If `L-BFGS` stalls on a GBn2 sulfur screening discontinuity (`S_S < 0` on
   `Cys`/`Met`), short pure steepest-descent steps bridge the discontinuity
   before restarting `L-BFGS`. On very large crystal assemblies where initial
   hydrogen placement produces stretched X–H bonds, a zero-heavy-mass H-only
   local relaxation resolves them with `0.0 Å` heavy-atom drift.
4. Optional Amber minimization: `--engine amber|sander|pmemd` runs serial Amber
   GBn2 minimization with identical restraints and convergence criteria.

## 4. Protonation checks and force-field transfer

At baseline and after every modification step, PROPKA (`--protonation propka`,
`--ph 7.4`) re-evaluates native titratable residues (`HIS` `HID`/`HIE`/`HIP`,
plus `ASP`/`GLU`/`LYS`/`CYS` flags). Introduced ethylenediamine ammoniums
(`N31`) stay fixed at `+1` and introduced succinyl carboxylates (`OCO`) stay
fixed at `−1`, even when both coexist in a mixed or bivalent terminal residue
(`ASM`, `GLM`, `LYM`). Pass `--protonation fixed` to disable dynamic native
protonation updates.

Three force-field profiles are supported: `ff14SB` (default), `ff19SB`
(preserving `24 × 24` backbone CMAP terms across Amber, OpenMM, and GROMACS
exports), and `ff99SBildn`. All profiles share the same custom RESP partial
charges and dedicated `JC`/`ZC` torsion parameters while keeping native
parent-residue bonded parameters from the selected force field.

## 5. Mixed supercharging (`mix`): scientific caveats

Mixed ampholytic / charge-patterned supercharging is well-established in
computational protein design and colloid/biomolecular electrostatics for tuning
net charge, dipole moment, and patchiness independently (e.g., ampholytic and
pseudo-zwitterionic surface patterning:
[10.1021/acscentsci.5c00519](https://doi.org/10.1021/acscentsci.5c00519),
[10.1146/annurev-chembioeng-100722-105929](https://doi.org/10.1146/annurev-chembioeng-100722-105929),
[10.1021/acs.chemrev.6c00267](https://doi.org/10.1021/acs.chemrev.6c00267),
[10.1016/j.actbio.2018.12.012](https://doi.org/10.1016/j.actbio.2018.12.012)).
Two explicit caveats apply when using `supercharge-protein mix`:

1. **Wet-lab chemical non-orthogonality:** Standard EDC/ethylenediamine
   carboxyl amidation and succinic anhydride amine acylation are **not mutually
   orthogonal in one pot**. If run sequentially in solution without protection
   or solid-phase masking, newly introduced amines can react with succinic
   anhydride and newly introduced succinyl carboxylates can undergo EDC
   coupling or cross-linking. Experimental supercharging studies therefore
   prepare cationized and anionized proteins in separate reactions
   (e.g., Treuel et al., *ACS Nano* 2014,
   [10.1021/nn405019v](https://doi.org/10.1021/nn405019v); Maddigan et al.,
   *Chem. Sci.* 2018, [10.1039/c8sc00825f](https://doi.org/10.1039/c8sc00825f)),
   or rely on solid-phase/protecting-group masking for site-differential
   modification ([10.18257/raccefyn.163](https://doi.org/10.18257/raccefyn.163)).
   In `supercharge-protein mix`, introduced arms are locked against
   cross-reaction so the software generates clean in silico charge-patterned
   models.
2. **Ranking asymmetry and order dependence:** Cationization ranks sites by
   electrostatic potential (`coulomb`/`apbs`/`pbsa`), whereas anionization ranks
   sites by solvent-accessible volume (`accessible-volume-v1`). Adding a
   succinylated lysine (`−2 e` shift) locally shifts electrostatic potential on
   neighboring carboxylates, while adding a bulky aminoethyl-amide (`+2 e`
   shift) alters local sterics and accessibility. Consequently:
   - `--order alternate --start-with cationize` (default) evaluates step 1 on
     the unperturbed native electrostatic field, then interleaves steps
     proportionally to the target counts (with per-step re-ranking on).
   - `--order alternate --start-with anionize`, `--order cationize-first`, and
     `--order anionize-first` can select different local site orders for the
     same target percentages.
   - Always report `--order`, `--start-with`, and `--solver` (or archive
     `MIX_SITE_ORDER.csv` and `MIX_COMPLETE.json`) alongside mixed-mode results.
