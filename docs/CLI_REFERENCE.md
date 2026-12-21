# CLI Reference, Inputs, Outputs & Complexes

`supercharge-protein` exposes nine subcommands:

```text
supercharge-protein {fetch, model, check, prepare, cationize, anionize, mix, pack-library, doctor}
```

Installing the package also provides backward-compatible `cationize-protein` and
`anionize-protein` console aliases (where `cationize-protein run ...` and
`anionize-protein run ...` forward cleanly to the unified core).

## Contents

- [1. Helper subcommands](#1-helper-subcommands)
- [Input PDB requirements and troubleshooting](#input-pdb-requirements-and-troubleshooting)
- [2. Supercharging subcommands: `cationize`, `anionize`, and `mix`](#2-supercharging-subcommands-cationize-anionize-and-mix)
- [3. Custom site order files (`--site-order`)](#3-custom-site-order-files---site-order)
- [4. Output directory layout and verified resume](#4-output-directory-layout-and-verified-resume)
- [5. Export formats](#5-export-formats)
- [6. Re-assembling ligands, cofactors, and membranes](#6-re-assembling-ligands-cofactors-and-membranes)

---

## 1. Helper subcommands

| Command | Purpose |
|---|---|
| `doctor [--json]` | Reports Python runtime, OpenMM GPUs, all 63 templates, and optional binaries. |
| `fetch [--pdb ID] [--uniprot ACC] -o DIR` | Downloads RCSB PDB and/or UniProt JSON, FASTA, and disulfide table. |
| `model --method {modeller,esmfold} --fasta FILE -o DIR` | Optional full-length modeling of missing loops/residues before `prepare`. |
| `check PDB [--json PATH]` | Read-only geometry, chain, disulfide, and clash check. |
| `prepare PDB -o DIR [--ph 7.4] [--uniprot-record JSON]` | PDBFixer heavy-atom repair, UniProt `CYX` check, and PROPKA histidines. |
| `pack-library --dir DIR --mode MODE --template ...` | Packages custom `.lib` + `.frcmod` into verified `manifest.json` ([guide](CUSTOM_PARAMETERS.md)). |

Run `supercharge-protein <command> --help` for full option lists on helper
commands.

### Input PDB requirements and troubleshooting

`prepare`, `cationize`, `anionize`, and `mix` expect a **clean, protein-only**
PDB (`ATOM` records, optional `SSBOND`/`TER`, `≥ 2` residues per chain). Always
start with the read-only preflight check:

```sh
# Optional: download RCSB PDB + UniProt FASTA/disulfides
supercharge-protein fetch --pdb 1AKI -o downloaded

# Read-only audit (exits non-zero on blocking errors; --json for full report)
supercharge-protein check protein_only.pdb --json check_report.json

# Conservative repair (0.0 Å heavy drift): missing side chains/OXT, CYX, HID/HIE/HIP
supercharge-protein prepare protein_only.pdb \
  --uniprot-record downloaded/uniprot.json -o prepared
```

`prepare` repairs only **missing side-chain and `OXT` heavy atoms**, checks
UniProt disulfides (`CYX`), and assigns initial histidine states
(`HID`/`HIE`/`HIP` via PROPKA, or keeps supplied states with
`--protonation fixed`). It intentionally refuses to guess missing loops, pick
between `altLoc` conformers or NMR `MODEL`s, delete ligands, or mutate
non-standard residues silently.

| `check` issue / symptom | Severity | What it means & how to fix it |
|---|---|---|
| `missing_heavy_atoms` (side chain) / `missing_terminal_oxygen` | Error / Warn | Repaired by `prepare` (PDBFixer inserts only missing atoms at `0.0 Å` drift on existing heavy atoms) |
| `histidine_tautomer_unspecified` (`HIS`) | Warning | Assigned by `prepare` (PROPKA sets `HID`/`HIE`/`HIP` at `--ph 7.4`) |
| `missing_hydrogens` | Warning | Safe to keep; `cationize`/`anionize`/`mix` add and minimize hydrogens at baseline (`0%`) |
| `unsupported_residue` (`HOH`, ions, ligands, glycans, `MSE`, `PTR`) | Error | Strip `HETATM` solvent/ions/ligands before `prepare` (re-attach afterward, Section 6); convert `MSE` to `MET` if appropriate |
| `alternate_locations` (`altLoc`) | Error | Keep a single conformer (`A` or blank) per residue and clear column 17 before `prepare` (see snippet in [QUICKSTART.md](QUICKSTART.md#2-running-on-your-own-protein)) |
| `multiple_models` (NMR `MODEL`/`ENDMDL`) | Error | Extract a single coordinate model (e.g., `MODEL 1`) into a separate PDB |
| `peptide_chain_gap` / missing backbone or loops | Error | Rebuild missing segments with `supercharge-protein model --method {modeller,esmfold}` (or AlphaFold/MODELLER) before `prepare`; insert `TER` at true chain breaks |
| `severe_steric_clash` (`< 0.5 Å`) / `duplicate_atom` | Error | Remove duplicated atom records or relax/fix overlapping crystal coordinates before `prepare` |
| `single_residue_chain` | Error | Every chain/segment must have `≥ 2` covalently linked residues; remove isolated 1-residue fragments |
| `disulfide_geometry` / `unpaired_cyx` / `invalid_disulfide_declaration` | Error | Verify `SSBOND` residue IDs and `SG–SG` distance (`1.7–2.5 Å`), or pass `--uniprot-record downloaded/uniprot.json` to `prepare` |
| Multimers & insertion codes | Supported | Original chains, numbering, and PDB insertion codes are preserved end-to-end |

---

## 2. Supercharging subcommands: `cationize`, `anionize`, and `mix`

### Inputs, outputs, and targets

| Flag | Scope | Description | Default |
|---|---|---|---|
| `-i`, `--pdb PATH` | all | Prepared native PDB (complete heavy atoms, explicit `HID`/`HIE`/`HIP`) | `None` |
| `--topology PATH` | all | Protein-only topology (`.parm7`, `.top`, `.psf`, `.xml`); pairs with `--coordinates` | `None` |
| `--coordinates PATH` | all | Coordinates matching `--topology` (`.rst7`, `.gro`, `.crd`/`.pdb`, `state.json`) | `None` |
| `-o`, `--output DIR` | all | New run folder, or verified run folder to resume | `None` |
| `-p`, `--percentages N [...]` | cat, ani | Cumulative modification targets (`0%` always saved) | `25 50 75 100` |
| `--cationize PCT` / `--anionize PCT` | mix | Target modification percentages (`0–100`) per chemistry | Required |
| `--order MODE` | mix | `alternate`, `cationize-first`, or `anionize-first` | `alternate` |
| `--start-with MODE` | mix | Step 1 chemistry for `alternate`: `cationize` or `anionize` | `cationize` |
| `-f`, `--formats FMT [...]` | all | Export formats: `amber`, `openmm`, `gromacs` | `amber` |
| `--parameters DIR` | cat, ani | Custom library dir (`.lib` + `manifest.json` + `.frcmod`) | Bundled |
| `--cationize/anionize/mixed-parameters` | mix | Per-library custom directory overrides | Bundled |

### Core scientific settings

| Flag | Scope | Description | Default |
|---|---|---|---|
| `--force-field FF` | all | `ff14SB`, `ff19SB` (backbone CMAP), or `ff99SBildn` | `ff14SB` |
| `--protonation MODE` | all | Native titratable check at each step: `propka` or `fixed` | `propka` |
| `--ph FLOAT` | all | Target PROPKA pH (`0.0–14.0`; introduced ions stay fixed) | `7.4` |
| `--engine ENGINE` | all | Minimization engine: `openmm`, `amber`, `sander`, `pmemd` | `openmm` |
| `--restraint-atoms SCOPE` | all | `backbone` (`N/CA/C/O` + `CYX`), `heavy` (docking), or `none` (free) | `backbone` |
| `--solver SOLVER` | cat, mix | Electrostatics model: `coulomb`, `apbs`, or `pbsa` | `coulomb` |

### Performance, site selection, and TOML config

| Flag | Scope | Description | Default |
|---|---|---|---|
| `--platform PLAT` | all | `auto` (`CUDA`→`OpenCL`→`CPU`), `CUDA`, `OpenCL`, `CPU`, `Reference` | `auto` |
| `-j`, `--threads VAL` | all | CPU threads (`auto`: up to 8 on CPU, 1 with GPU) or int | `auto` |
| `--rerank-each-step` | all | Re-rank on minimized structure each step (always on in `mix alternate`) | `False` |
| `--site-order PATH` | cat, ani | Custom site order file (plain text, CSV, or `SITE_ORDER.csv`) | `None` |
| `--cationize/anionize-site-order` | mix | Separate custom site-order files per chemistry | `None` |
| `--export-every-step` | all | Export and validate every step, not just target percentages | `False` |
| `-v`, `--verbose` | all | Enable debug-level logging | `False` |
| `-c`, `--config PATH` | all | Load TOML config (CLI flags override file values) | `None` |
| `--init-config PATH` | all | Write annotated TOML template to `PATH` and exit | `None` |
| `--write-config PATH` | all | Save resolved settings to `PATH` (`OUTPUT/run.toml` saved on completion) | `None` |

### Advanced physics, ranking, and minimization options

| Flag | Scope | Description | Default |
|---|---|---|---|
| `--probe-radius Å` | cat, ani | Accessible sampling probe radius (`--cationize/anionize-probe-radius` in `mix`) | `1.369` / `1.4` |
| `--sampling-spacing Å` | all | Lattice spacing inside candidate sampling spheres | `1.0` |
| `--sphere-radius Å` | all | Sampling sphere radius around target groups | `5.0` |
| `--temperature K` | cat, mix | Temperature for Debye screening & Boltzmann weights | `298.0` |
| `--solvent-dielectric` | cat, mix | Bulk solvent relative permittivity | `78.5` |
| `--salt M` | cat, mix | Symmetric monovalent salt concentration | `0.15` |
| `--solute-dielectric` | cat, mix | Interior solute dielectric (`apbs`/`pbsa` only) | `2.0` |
| `--pb-ion-radius Å` | cat, mix | Stern ion exclusion radius (`apbs`/`pbsa` only) | `2.0` |
| `--pb-spacing Å` | cat, mix | Maximum fine-grid spacing (`apbs`/`pbsa` only) | `0.75` |
| `--apbs` / `--pbsa PATH` | cat, mix | Explicit `apbs` or Amber `pbsa` binary path | Auto |
| `--pbsa-nonlinear` | cat, mix | Nonlinear PB in `pbsa` instead of linear ICCG | `False` |
| `--keep-maps` | cat, mix | Keep per-step APBS/PBSA `.dx` potential maps | `False` |
| `--engine-executable` | all | Explicit serial Amber `sander` or `pmemd` path | Auto |
| `--restraint-k` | all | Harmonic restraint force constant (`kcal/(mol Å²)`) | `10.0` |
| `--min-tolerance` | all | RMS force convergence tolerance (`kcal/(mol Å)`) | `0.1` |
| `--min-steps` | all | Maximum minimizer iterations per step | `20000` |
| `--beam-width` | all | Steric 60° rotamer beam-search width | `8` |

---

## 3. Custom site order files (`--site-order`)

Accepted in three formats (validated against the input topology before step 1).
For bivalent termini carrying two target groups of the same chemistry (a
C-terminal `ASP`/`GLU` in `cationize` with side-chain and C-terminal `−COO⁻`,
or an N-terminal `LYS` in `anionize` with N-terminal and side-chain `−NH₃⁺`),
specify `side` or `terminal` explicitly, and list both entries in whichever
order they react. Writing just `A:585` or leaving `group` empty on a bivalent
terminus raises an ambiguity error:

1. **Plain-text list** (blank lines and `#` comments ignored; chain optional for
   single-chain inputs):
   ```text
   # chain:residue[:side|terminal]: cationize example with bivalent C-term GLU585
   A:56
   A:GLU60
   A:585:terminal    # C-terminal alpha-carboxyl of GLU585
   A:585:side        # side-chain carboxyl of the same GLU585
   ```
2. **Custom CSV:** requires a `residue` column plus optional `chain`,
   `residue_name`, `group` (`side` or `terminal`; may be blank for single-group
   residues), and `step` columns:
   ```csv
   chain,residue,group
   A,1,terminal
   A,1,side
   A,56,
   A,60,side
   ```
   *(Anionize example where `A,1` is a bivalent N-terminal `LYS`: its N-terminal
   α-amine is modified first, then its ε-amine side chain; `A,56` has a single
   amine so `group` can be left blank.)*
3. **Saved `SITE_ORDER.csv`:** pass directly from a previous run for exact
   cross-machine replay.

If the file lists fewer sites than needed to reach the highest requested
percentage, the listed sites are modified first and the built-in ranking rule
selects any remaining sites.

---

## 4. Output directory layout and verified resume

### Single-mode runs (`cationize` / `anionize`)

```text
OUTPUT/
├── RUN.json                  # Config fingerprint, environment metadata, software hashes
├── run.toml                  # Portable resolved TOML config (relative paths)
├── SITE_ORDER.csv            # Exact step-by-step ranking, scores, and residue transitions
├── RUN_COMPLETE.json         # Written only after all targets and round-trip checks pass
├── residue_templates/        # Hash-verified copies of the .lib, .frcmod, and manifest used
├── 0/                        # Native baseline checkpoint (0%)
│   ├── protein.pdb
│   ├── system.xml / state.json
│   └── exports/              # Requested Amber, OpenMM, and/or split GROMACS files
├── 25/  50/  75/  100/       # Requested cumulative checkpoints (independent copies)
└── internal/steps/           # Step-level checkpoints for verified resume
```

### Mixed runs (`mix`)

- **`--order alternate`:** writes `0/`, `alt_cat<C>_ani<A>/` (with
  `protein.pdb` and `exports/`), `SITE_ORDER_MIX.csv`,
  `SITE_ORDER_CATIONIZE.csv`, `SITE_ORDER_ANIONIZE.csv`, `MIX_COMPLETE.json`,
  `run.toml`, `internal/steps/`, and `residue_templates/` (containing all three
  libraries: `cationize/`, `anionize/`, and `mixed/`).
- **`--order cationize-first` / `anionize-first`:** writes `0/`, the first-stage
  and combined final stage directories, `SITE_ORDER_CATIONIZE.csv`,
  `SITE_ORDER_ANIONIZE.csv`, `MIX_COMPLETE.json`, `run.toml`,
  `internal/stage1_<mode>/` & `internal/stage2_<mode>/`, and
  `residue_templates/`.

### Resume guarantees

Re-running a command pointing `-o` at an existing incomplete directory verifies
the config fingerprint and SHA-256 hashes of every completed checkpoint before
resuming from the last verified step. Incompatible flags or modified input files
are rejected cleanly rather than silently mixing settings.

---

## 5. Export formats

Every requested checkpoint exports into `exports/`:

| Format | Key files in `exports/` | Notes |
|---|---|---|
| **Amber** (`-f amber`) | `system.parm7`, `system.rst7`, `protein.lib`, `parameters.frcmod`, `ATOM_TYPES.csv`, `rebuild.in` | Dihedral types deduplicated; `ff19SB` CMAP verified |
| **OpenMM** (`-f openmm`) | `system.xml`, `state.json`, `protein.pdb` | Direct load via `XmlSerializer.deserialize` |
| **GROMACS** (`-f gromacs`) | `system.top`, `system.gro`, `forcefield.itp`, `protein.itp` | `CP_` atom-type namespace; ligand-safe; CMAP kept |

---

## 6. Re-assembling ligands, cofactors, and membranes

Because `supercharge-protein` modifies protein-only coordinates, strip ligands,
cofactors, waters, and ions before `prepare` (using `--restraint-atoms heavy` if
you want binding-pocket side chains anchored to crystal coordinates), then
combine the exported modified protein with your independently parameterized
ligand:

- **GROMACS:** `#include "forcefield.itp"` and `#include "protein.itp"` from
  `exports/`, then `#include` your ligand `[ atomtypes ]` (with distinct names;
  protein types use the `CP_` prefix) and molecule `.itp` in `system.top`, and
  append ligand coordinates to `system.gro`.
- **ParmEd / OpenMM / Amber:** load `exports/system.parm7` + `exports/system.rst7`
  together with your ligand `parm7`/`rst7` using `parmed.load_file(...)`, add
  them (`complex = protein + ligand`), verify atom order, disulfide `SG–SG`
  bonds, `ff19SB` CMAP tables, and single-point vacuum energies, then solvate
  and neutralize as usual.
- **Amber `tleap`:** source `leaprc.protein.ff14SB`, load
  `exports/parameters.frcmod` and `exports/protein.lib` (or the individual
  libraries from `residue_templates/`), plus your ligand `.frcmod`/`.mol2`.
