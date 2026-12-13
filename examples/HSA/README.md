# HSA supercharging example (cationization & anionization)

This folder provides the prepared 585-residue native human serum albumin
structure (`1n5u_native_ready.pdb`, 17 `CYX` disulfides, 99 carboxyl groups,
60 amine groups) and two portable configuration files to reproduce either
series directly with `supercharge-protein`:

```sh
# From examples/HSA/:
supercharge-protein cationize --config run_cationize.toml
supercharge-protein anionize  --config run_anionize.toml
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

### Anionization (`60` amines: `59 LSU`, `1 ASZ`)

| Level | Modified residues | Atoms | Net charge, e | Disulfides |
|---|---:|---:|---:|---:|
| `0%` | 0 | 9,228 | −14 | 17 |
| `25%` | 15 | 9,363 | −44 | 17 |
| `50%` | 30 | 9,498 | −74 | 17 |
| `75%` | 45 | 9,633 | −104 | 17 |
| `100%` | 60 | 9,768 | −134 | 17 |
