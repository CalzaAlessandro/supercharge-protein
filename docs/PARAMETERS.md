# Parameter Libraries, QM Torsions & Validation

`supercharge-protein` bundles 63 validated Amber-coherent RESP residue
templates organized in three mutually compatible libraries under
[`parameters/`](../parameters/README.md):

- `parameters/cationize/`: 32 templates + `cationize_torsions.frcmod` (`JC`)
- `parameters/anionize/`: 28 templates + `anionize_torsions.frcmod` (`ZC`)
- `parameters/mixed/`: 3 templates (`ASM`, `GLM`, `LYM`, using both `JC` and `ZC`)

All 63 templates load cleanly together in Amber 25 `tleap`, OpenMM (`ff14SB`,
`ff19SB` with CMAP, `ff99SBildn`), and split GROMACS exports.

## Contents

- [1. Template inventory (63 states)](#1-template-inventory-63-states)
- [2. Capped-model QM/RESP parameterization protocol](#2-capped-model-qmresp-parameterization-protocol)
- [3. Dedicated alkyl-amide carbon types (`JC` and `ZC`)](#3-dedicated-alkyl-amide-carbon-types-jc-and-zc)
- [4. Multi-force-field, engine, and MD verification](#4-multi-force-field-engine-and-md-verification)
- [5. Supplying custom parameter libraries](#5-supplying-custom-parameter-libraries)

---

## 1. Template inventory (63 states)

### Cationization (`parameters/cationize/`, 32 states)

- **Side-chain & N-terminal Asp/Glu (4):** internal `ASC` (`+1`), `GLC` (`+1`);
  N-terminal `ASX` (`+2`), `GLX` (`+2`). (`ASC`, `GLC`, `ASX`, and C-terminal
  `LET` retain the validated HSA reference charges.)
- **C-terminal α-carboxyl states for all 20 amino acids + protonation/disulfide
  variants (26):** `ALT`, `ART`, `ANT`, `AST` (`0`), `CYT`, `GNT`, `GLT` (`0`),
  `GYT`, `HET`, `ILT`, `LET`, `LYT` (`+2`), `MTT`, `PHT`, `PRT`, `SET`, `THT`,
  `TRT`, `TYT`, `VAT`, plus `HDT` (`HID`), `HPT` (`HIP`, `+2`), `CXT` (`CYX`
  disulfide), `CMT` (`CYM`, `0`), and C-terminal side-only `ASZ` (`0`), `GLZ`
  (`0`).
- **Doubly modified C-terminal Asp/Glu (2):** `ASD` (`+2`), `GLD` (`+2`).

### Anionization (`parameters/anionize/`, 28 states)

- **Lysine side-chain & double-modification states (5):** internal `LSU` (`−1`),
  N-terminal side-only `LSN` (`0`), C-terminal side-only `LSC` (`−2`),
  N-terminal α-amine only `LYZ` (`0`), doubly succinylated N-terminal `LSB`
  (`−2`).
- **N-terminal α-amine states for the other 19 amino acids + variants (23):**
  `ALZ`, `ARZ` (`0`), `ANZ`, `ASZ` (`−2`), `CYZ`, `GNZ`, `GLZ` (`−2`), `GYZ`,
  `HEZ`, `ILZ`, `LEZ`, `MTZ`, `PHZ`, `PRZ`, `SEZ`, `THZ`, `TRZ`, `TYZ`, `VAZ`,
  plus `HDZ` (`HID`), `HPZ` (`HIP`, `0`), `CXZ` (`CYX` disulfide), `CMZ`
  (`CYM`, `−2`).

### Mixed bivalent terminal states (`parameters/mixed/`, 3 states)

Required for complete mixed-mode coverage without skipping terminal Asp, Glu,
or Lys residues:

| Template | Parent & context | Side chain | Terminus | Net charge | Fitted charge, e | ESP RRMS (`alpha` / `extended`) |
|---|---|---|---|---:|---:|---:|
| **`ASM`** | N-term `ASP` | Amidated (`+1`, `JC`) | Succinylated (`−1`) | `0 e` | `+0.000003` | `0.0327` / `0.0304` |
| **`GLM`** | N-term `GLU` | Amidated (`+1`, `JC`) | Succinylated (`−1`) | `0 e` | `0.000000` | `0.0330` / `0.0304` |
| **`LYM`** | C-term `LYS` | Succinylated (`−1`, `ZC`) | Amidated (`+1`, `JC`) | `0 e` | `+0.000002` | `0.0258` / `0.0347` |

---

## 2. Capped-model QM/RESP parameterization protocol

All fitted templates follow the Amber `ff14SB`-compatible two-conformer RESP
protocol in Gaussian 16 and AmberTools:

1. Context-matched capping: `ACE`–residue–`NME` for internal residues,
   residue–`NME` for N-terminal residues, `ACE`–residue for C-terminal
   residues, and an explicit neutral `ACE–CYX–NME` partner with fixed canonical
   charges for disulfide-linked terminal cysteines (`CXT`, `CXZ`).
2. Conformer geometry optimization and Merz–Kollman ESP: two backbone
   conformations (`alpha` and `extended`) are optimized at `HF/6-31G(d)` with
   backbone dihedrals and polar X–H bonds restrained to preserve backbone state
   and protonation. For neutral (`q = 0`) zwitterionic states (cationize `AST`,
   `GLT`, `ASZ`, `GLZ`, `CMT`, and mixed `ASM`, `GLM`, `LYM`), geometry
   optimization runs in PCM water (`SCRF=(PCM,Solvent=Water)`) with
   trans-frozen tails to prevent artificial gas-phase salt-bridge collapse,
   followed by Amber-standard gas-phase `HF/6-31G(d) Pop=MK IOp(6/33=2,6/42=6)`
   ESP evaluation on the PCM-optimized geometries.
3. Two-stage multi-conformer RESP: joint fit across both conformers with
   canonical `ACE`/`NME` (and `CYX` partner) charges fixed, chemically
   equivalent atoms constrained together, and exact integer total residue charge
   recovered within `3 × 10⁻⁶ e`.
4. ESP fit quality: charged cationization templates (`23` fitted states) reach
   a median ESP RRMS of `0.028` (`0.015–0.063`), and neutral PCM-refitted
   states (`AST`, `GLT`, `ASZ`, `GLZ`, `CMT`) reach `0.055–0.100` (13–45% lower
   than unscreened gas-phase optimization). All `28` anionization states reach
   a median ESP RRMS of `0.024` (`0.013–0.042`), and mixed bivalent termini
   (`ASM`, `GLM`, `LYM`) reach `0.026–0.035`.

---

## 3. Dedicated alkyl-amide carbon types (`JC` and `ZC`)

In Amber `parm10`/`ff14SB`, applying generic `CT` to the `CH₂` carbon adjacent
to an introduced side-chain amide nitrogen triggers the legacy proline/backbone
`CT–CT–N–C` dihedral term, inflating the alkyl-amide rotational barrier by
`4–6 kcal/mol`. Rather than modifying `CT–CT–N–C` globally (which would alter
native `PRO`, `HYP`, and `ff99SBildn` backbones), `supercharge-protein` defines
two dedicated `sp³` `CH₂` carbon types verified **completely unused** (case-insensitively)
across all `429` Amber 25 (`parm` + `lib`) types and all OpenMM XML force fields:

- **`JC`** ([`cationize_torsions.frcmod`](../parameters/cationize/cationize_torsions.frcmod)):
  assigned to the first ethylenediamine arm `CH₂` carbon adjacent to the amide
  nitrogen across all 32 cationize templates and the amidated arm of `ASM`,
  `GLM`, and `LYM`. Clones Amber `CT` mass, LJ, bonds, angles, and generic
  torsions while fitting `C–N–JC–CT` (`tau1`) to a relaxed
  `ωB97X-D/6-311++G(d,p)` SMD-water scan (`V₁ = 0.256 [0°]`,
  `V₂ = 0.759 [0°]`, `V₃ = 0.353 [0°] kcal/mol`).
- **`ZC`** ([`anionize_torsions.frcmod`](../parameters/anionize/anionize_torsions.frcmod)):
  assigned to succinylated lysine `CE` (`LSU`, `LSN`, `LSC`, `LSB`, and `LYM`;
  `CB`/`CG`/`CD` use `CT` and N-succinylated proline `PRZ` ring `CD` stays
  `CT`). Clones Amber `CT` mass, LJ, bonds, angles, and generic torsions while
  fitting `CT–ZC–N–C` (`CD–CE–NZ–S1`, `tA`) to a relaxed
  `ωB97X-D/6-311++G(d,p)` SMD-water scan (`V₁ = 0.233 [180°]`,
  `V₂ = 0.128 [0°]`, `V₃ = 0.126 [0°] kcal/mol`).

### QM vs MM torsion benchmark summary (GBn2 relaxed vs `ωB97X-D/6-311++G(d,p)` SMD water)

| Torsion | Unpatched `CT` (GBn2) | With custom type (`JC` / `ZC`, GBn2) | QM SMD water reference |
|---|---:|---:|---:|
| Cationize `C–N–JC–CT` (`tau1`) barrier | `9.60 kcal/mol` | `5.41 kcal/mol` | `5.26 kcal/mol` |
| Cationize `C–N–JC–CT` (`tau1`) RMSE | `1.481 kcal/mol` | `0.215 kcal/mol` | n/a |
| Cationize `N–C1–C2–N3` (`ASC` / `GLC`) RMSE | n/a | `0.97` / `0.78 kcal/mol` (transferred Amber terms) | n/a |
| Anionize `CT–ZC–N–C` (`tA`) barrier | `11.79 kcal/mol` | `5.67 kcal/mol` | `5.63 kcal/mol` |
| Anionize `CT–ZC–N–C` (`tA`) RMSE | `1.998 kcal/mol` | `0.094 kcal/mol` | n/a |
| Anionize `tB`, `tC`, `tD` arm torsions RMSE | n/a | `0.97`, `1.37`, `0.58 kcal/mol` (transferred Amber terms) | n/a |

---

## 4. Multi-force-field, engine, and MD verification

### Template × force-field matrix (`189/189`)

Every bundled template (`32 + 28 + 3 = 63`) is verified in unit tests across all
three supported force fields (`ff14SB`, `ff19SB` with `24 × 24` CMAP, and
`ff99SBildn`, totaling `189/189` combinations) in both vacuum and GBn2 implicit
solvent with exact formal-charge preservation and finite energies/forces.

### Standalone Amber 25 `tleap` and external engine single-point checks

All 32 cationize, 28 anionize, and 3 mixed bivalent terminal templates load
with `Errors = 0` in Amber 25 `tleap` alongside `leaprc.protein.ff14SB`,
`cationize_torsions.frcmod`, and `anionize_torsions.frcmod`, including chimeric
peptides combining `JC`, `ZC`, native `PRO`, and `ASM`/`GLM`/`LYM` in one
topology.

In vacuum single-point comparisons on matching coordinates, Amber `sander` and
`pmemd` agree with OpenMM within `4 × 10⁻⁵` of total energy on `100%` HSA
(`27,453` dihedral types) and α-hemolysin (`85,064` dihedral types), and within
`0.79 kJ/mol` on crambin and lysozyme. GROMACS (9-decimal coordinates) agrees
with OpenMM within `0.042 kJ/mol` across `ff14SB`, `ff19SB` (with CMAP), and
`ff99SBildn` (round-trip ParmEd/OpenMM split ITP difference
`≤ 1.14 × 10⁻⁵ kJ/mol`).

End-to-end benchmarks pass on macOS arm64 (`OpenCL`/`CPU`), Linux x86_64
(`CPU`), and NVIDIA L40S (`CUDA 12`) across proteins from 46 residues (`1CRN`)
to 4,044 residues (`1DP0`), including full 585-residue HSA (`1N5U`)
cationization and anionization series.

### Explicit-solvent dipeptide MD validation

For cationization (`ASC`, `GLC`), `3 × 40 ns` explicit-water dipeptide MD
across `ff14SB` and `ff19SB` yields an `N–C1–C2–N3` trans population of
`3.4–5.0%`, matching the Boltzmann-weighted `ωB97X-D/6-311++G(d,p)` SMD-water
reference (`4.6%`).

For anionization (`LSU` vs native `LYS` and `ASP` across `ff14SB` and `ff19SB`),
`3 × 20 ns` (`60 ns` per system, `360 ns` total, mean ± sample SD across
`n = 3` replicas, `ddof=1`) explicit-water dipeptide MD summarizes backbone
transferability, side-chain sampling, and carboxylate hydration for the fitted
`ZC` torsion parameters:

- **Backbone (`φ`/`ψ`):** `LSU` follows the same `ff14SB` to `ff19SB` trend as
  native `LYS` (`PPII` decreases while `β` increases), with moderate population
  offsets across `n = 3` replicas (`ff14SB`: `α_R = 19.3 ± 6.5%`,
  `PPII = 59.5 ± 4.6%`, `β = 14.8 ± 3.2%`, vs `LYS` `25.1 ± 0.2%`,
  `52.6 ± 1.4%`, `13.4 ± 2.2%`; `ff19SB`: `α_R = 18.3 ± 3.4%`,
  `PPII = 42.6 ± 5.9%`, `β = 28.3 ± 2.8%`, vs `LYS` `26.7 ± 0.6%`,
  `32.3 ± 1.4%`, `24.1 ± 3.1%`), and `α_L = 0.0 ± 0.0%`.
- **Side-chain `χ₁`, `ZC` torsions, and hydration:** `LSU` samples all three
  `χ₁` states (`ff14SB`: `g⁻ = 48.9 ± 5.5%`, `t = 34.2 ± 10.5%`,
  `g⁺ = 16.8 ± 14.8%`; `ff19SB`: `g⁻ = 46.8 ± 6.8%`, `t = 46.3 ± 6.7%`,
  `g⁺ = 6.9 ± 10.5%`) and all three `tA` (`CD–CE–NZ–S1`, `ZC`) rotamers
  symmetrically (`ff14SB`: `trans = 24.0 ± 0.5%`, `g⁺ = 37.7 ± 1.0%`,
  `g⁻ = 38.3 ± 1.2%`; `ff19SB`: `trans = 24.5 ± 3.2%`, `g⁺ = 33.9 ± 8.8%`,
  `g⁻ = 41.6 ± 7.2%`), shows minimal self-back-biting to the backbone
  (`≤ 1.2%` H-bond occupancy), and shows comparable first-shell carboxylate
  hydration relative to native `ASP` (`5.95 ± 0.11` vs `5.87 ± 0.05` waters
  within `3.2 Å` in `ff14SB`; `5.85 ± 0.04` vs `5.65 ± 0.04` in `ff19SB`).

### Qualification limits

- Parameter checks establish self-consistent Amber/OpenMM/GROMACS transfer and
  QM conformational fidelity on model peptides; they do not replace experimental
  validation on new protein systems.
- Old Amber or GROMACS builds without CMAP support cannot run `ff19SB` exports.

---

## 5. Supplying custom parameter libraries

You can override any bundled library without editing the package using
`--parameters DIR` (on `cationize`/`anionize`) or
`--cationize-parameters`, `--anionize-parameters`, `--mixed-parameters` (on
`mix`). A custom library directory must contain:

- `manifest.json`: template entries (`name`, `parent`, `context`,
  `modified_groups`, `formal_charge`, `library_sha256`, `status`).
- `<NAME>.lib` and `<NAME>.json`: Amber OFF template files and atom-mapping
  metadata matching the SHA-256 hashes in `manifest.json`.
- Optional `<mode>_torsions.frcmod`: custom atom types and bonded/torsion
  extensions that `supercharge-protein` loads into OpenMM, Amber, and GROMACS
  exports at runtime.

For the full step-by-step directory contract, Gaussian 16 (`HF/6-31G(d)` / PCM
zwitterion `--Link1--`), two-stage RESP, `ωB97X-D/6-311++G(d,p)` SMD torsion
fitting, and `tleap`/OpenMM verification workflow, see
[Custom Parameters & Re-Parameterization Guide](CUSTOM_PARAMETERS.md).
