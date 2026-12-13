# HSA supercharging example (cationization, anionization & mixed)

This folder provides the prepared 585-residue native human serum albumin
structure (`1n5u_native_ready.pdb`, 17 `CYX` disulfides, 99 carboxyl groups,
60 amine groups) and three portable TOML configuration files.

## Contents

- [Running the HSA configs](#running-the-hsa-configs)
- [Verified reference summaries (`ff14SB`, pH `7.4` PROPKA, `backbone` restraints)](#verified-reference-summaries-ff14sb-ph-74-propka-backbone-restraints)

## Running the HSA configs

```sh
# From examples/HSA/:
supercharge-protein cationize -c run_cationize.toml
supercharge-protein anionize  -c run_anionize.toml
supercharge-protein mix       -c run_mix.toml
```

Override any setting directly on the CLI (for example, to export all three
engine formats or anchor crystal heavy atoms for docking):

```sh
supercharge-protein mix -c run_mix.toml --start-with anionize \
  --restraint-atoms heavy -f amber openmm gromacs -o hsa_mix_docking
```

## Verified reference summaries (`ff14SB`, pH `7.4` PROPKA, `backbone` restraints)

### Cationization (`99` carboxyls: `ASC`, `GLC`, `ASX`, `LET`)

| Level | Modified residues | Net charge, e | Disulfides |
|---|---:|---:|---:|
| `0%` | 0 | −14 | 17 |
| `25%` | 25 | +36 | 17 |
| `50%` | 50 | +86 | 17 |
| `75%` | 74 | +134 | 17 |
| `100%` | 99 | +183 | 17 |

*His67 shifts from `HIP` to `HIE` between steps 91 and 92; buried sites use the
deterministic fallback at steps 96–99.*

### Anionization (`60` amines: `59 LSU`, `1 ASZ`)

| Level | Modified residues | Atoms | Net charge, e | Disulfides |
|---|---:|---:|---:|---:|
| `0%` | 0 | 9,228 | −14 | 17 |
| `25%` | 15 | 9,363 | −44 | 17 |
| `50%` | 30 | 9,498 | −74 | 17 |
| `75%` | 45 | 9,633 | −104 | 17 |
| `100%` | 60 | 9,768 | −134 | 17 |

*N-terminal Asp1 (`ASZ`) is modified at step 55; buried Lys106 uses the
deterministic fallback at step 60.*
