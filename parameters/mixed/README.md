# Mixed bivalent terminal residue templates (`ASM`, `GLM`, `LYM`)

This directory holds the 3 doubly modified bivalent terminal residue templates required for full-coverage mixed cationization + anionization without excluding terminal residues:

| Template | Parent & context | Side chain | Terminus | Net charge | ESP RRMS (`alpha` / `extended`) |
|---|---|---|---|---:|---:|
| **`ASM`** | N-terminal `ASP` | Amidated (`+1`, `JC`) | Succinylated (`−1`) | `0 e` | `0.0327` / `0.0304` |
| **`GLM`** | N-terminal `GLU` | Amidated (`+1`, `JC`) | Succinylated (`−1`) | `0 e` | `0.0330` / `0.0304` |
| **`LYM`** | C-terminal `LYS` | Succinylated (`−1`, `ZC`) | Amidated (`+1`, `JC`) | `0 e` | `0.0258` / `0.0347` |

## Parameterization protocol

- Two conformers (`alpha` and `extended`) capped with canonical Amber `NME` (`ASM`, `GLM`) or `ACE` (`LYM`).
- Geometry optimization at `HF/6-31G(d)` in PCM water (`SCRF=(PCM,Solvent=Water)`) with trans-frozen tails and fixed X–H bonds to prevent intramolecular zwitterion salt-bridge collapse.
- Gas-phase Merz–Kollman ESP (`HF/6-31G(d) Pop=MK IOp(6/33=2,6/42=6)`) on the PCM-optimized geometries, followed by two-stage multi-conformer RESP with fixed canonical cap charges.
- Validated with Amber 25 `tleap` (`leaprc.protein.ff14SB` + `cationize_torsions.frcmod` + `anionize_torsions.frcmod`) and OpenMM (`ff14SB`, `ff19SB` with CMAP, `ff99SBildn`).
