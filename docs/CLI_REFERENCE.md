# CLI Reference, Inputs, Outputs & Complexes

`supercharge-protein` exposes nine subcommands:

```text
supercharge-protein {fetch, model, check, prepare, cationize, anionize, mix, pack-library, doctor}
```

Installing the package also provides backward-compatible `cationize-protein` and
`anionize-protein` console aliases (where `cationize-protein run ...` and
`anionize-protein run ...` forward cleanly to the unified core).

---

## 1. Helper subcommands

| Command | Usage | Purpose |
|---|---|---|
| `doctor` | `supercharge-protein doctor [--json]` | Reports Python version, OpenMM platforms (`CUDA`/`OpenCL`/`CPU`), all 63 bundled RESP templates (`32 + 28 + 3`), and detected external binaries (`apbs`, `pbsa`, `sander`, `pmemd`, `tleap`, `gmx`, `MODELLER`, `ESMFold2`). |
| `fetch` | `supercharge-protein fetch [--pdb ID] [--uniprot ACC] -o DIR` | Downloads a deposited RCSB PDB file (preserved verbatim) and/or UniProt JSON, canonical/mature FASTA, and disulfide table into a new directory. |
| `model` | `supercharge-protein model --method {modeller,esmfold} --fasta FILE [-i PDB] -o DIR [--python EXE] [--esmfold-model {fast,full}] [--model-revision REV] [--device {auto,cpu,cuda}]` | Optional full-length modeling of missing loops/residues before `prepare`. `MODELLER` requires `-i PDB` (template); `ESMFold2` runs single-sequence prediction (`fast` default, `main` revision, `auto` device). Writes model, confidence/DOPE metadata, and provenance. |
| `check` | `supercharge-protein check PDB [--json PATH]` | Read-only check of atom records, chains, missing heavy atoms, disulfide S–S geometry, and heavy-atom clashes. Exits non-zero on blocking issues without creating directories. |
| `prepare` | `supercharge-protein prepare PDB -o DIR [--ph 7.4] [--protonation {propka,fixed}] [--uniprot-record JSON]` | Repairs missing heavy atoms with PDBFixer (retaining supplied heavy coordinates), maps canonical UniProt disulfides to `CYX` when `--uniprot-record` is supplied, and assigns histidine states (`HID`/`HIE`/`HIP`) via PROPKA (or retains input states with `fixed`). |
| `pack-library` | `supercharge-protein pack-library --dir DIR --mode {cationize,anionize,mixed} --template NAME:PARENT:CONTEXT:GROUPS:CHARGE [--allow-partial] [--fixed-ion ...]` | Packages custom `.lib` + `*.frcmod` templates for `--parameters`: fixes `tleap` `elmnt = -1` entries automatically, checks integer formal charges, writes `manifest.json` with SHA-256 digests, and verifies OpenMM `ff14SB` compilation ([guide](CUSTOM_PARAMETERS.md)). |

### Input PDB requirements

`prepare` and the supercharging commands expect a **protein-only** coordinate
file containing canonical amino acids (`ATOM` records, optional `SSBOND`/`TER`).
Common issues and fixes:

| Input issue | Handling |
|---|---|
| Water, ions, glycans, small-molecule ligands | Remove before `prepare`; re-assemble complexes after supercharging (Section 6). |
| Alternate locations (`altLoc`) | Keep conformer `A` (or blank) and clear column 17. |
| NMR ensembles (`MODEL` / `ENDMDL`) | Extract `MODEL 1` only. |
| Missing internal loops or terminal residues | Rebuild first with `model` (`MODELLER` or `ESMFold2`), then run `prepare`. |
| Close crystal contacts breaking PROPKA | `prepare` automatically runs PROPKA on a lightly relaxed temporary copy for pKa estimation while leaving `prepared/protein.pdb` heavy coordinates untouched (`0.0 Å` drift). |
| Multimers & insertion codes | Original chain IDs, residue numbers, and insertion codes (e.g. `1IGT`, 16 insertion codes) are preserved across `protein.pdb` and `exports/protein.pdb` unless tuples collide or exceed PDB 4-digit limits. |

---

## 2. Supercharging subcommands: `cationize`, `anionize`, and `mix`

### Inputs, outputs, and targets

| Flag | Applies to | Description | Default |
|---|---|---|---|
| `-i`, `--pdb PATH` | all three | Prepared native protein PDB (complete heavy atoms, explicit `HID`/`HIE`/`HIP`). Mutually exclusive with `--topology`. | `None` |
| `--topology PATH` | all three | Prepared protein-only topology: Amber (`.parm7`/`.prmtop`), GROMACS (`.top`), CHARMM (`.psf`), or OpenMM (`.xml`). Requires `--coordinates`. | `None` |
| `--coordinates PATH` | all three | Coordinates matching `--topology` (`.rst7`/`.inpcrd`, `.gro`, `.crd`/`.pdb`, or `state.json`). | `None` |
| `-o`, `--output DIR` | all three | New output directory, or an existing verified run directory to resume. | `None` |
| `-p`, `--percentages N [...]` | `cationize`, `anionize` | Cumulative modification levels (`0–100`; `0%` baseline is always saved). | `25 50 75 100` |
| `--cationize PCT` | `mix` | Target percentage of carboxyl groups to amidate (`0–100`). | `None` (required) |
| `--anionize PCT` | `mix` | Target percentage of amine groups to succinylate (`0–100`). | `None` (required) |
| `--order MODE` | `mix` | Execution schedule: `alternate` (default, balanced proportional interleaving), `cationize-first`, or `anionize-first`. | `alternate` |
| `--start-with MODE` | `mix` | Which chemistry takes step 1 in `--order alternate`: `cationize` (default, ranks on native electrostatics) or `anionize`. Ignored for sequential orders. | `cationize` |
| `-f`, `--formats FMT [...]` | all three | Force-field export formats: `amber`, `openmm`, `gromacs` (one or more). `protein.pdb` and OpenMM XML/JSON checkpoints are always saved. | `amber` |
| `--parameters DIR` | `cationize`, `anionize` | Custom residue library directory (`.lib` + `manifest.json` + `.frcmod`). | Bundled library |
| `--cationize-parameters DIR`, `--anionize-parameters DIR`, `--mixed-parameters DIR` | `mix` | Optional custom overrides for each of the three parameter libraries. | Bundled libraries |

### Core scientific settings

| Flag | Applies to | Description | Default |
|---|---|---|---|
| `--force-field FF` | all three | Protein force field: `ff14SB` (default), `ff19SB` (with `24 × 24` backbone CMAP), or `ff99SBildn`. | `ff14SB` |
| `--protonation MODE` | all three | Native titratable group handling at baseline and every step: `propka` (default) or `fixed`. | `propka` |
| `--ph FLOAT` | all three | Target pH for PROPKA checks (`0.0–14.0`). Introduced `+1` ammoniums (`N31`) and `−1` succinyl carboxylates (`OCO`) stay fixed. | `7.4` |
| `--engine ENGINE` | all three | Energy minimization engine: `openmm` (default), `amber`, `sander`, or `pmemd`. | `openmm` |
| `--restraint-atoms SCOPE` | all three | Restrained native atoms during minimization: `backbone` (`N/CA/C/O` + disulfides, MD default) or `heavy` (all unmodified crystal heavy atoms, docking mode). | `backbone` |
| `--solver SOLVER` | `cationize`, `mix` | Electrostatic potential solver for cationization steps: `coulomb` (default, built-in analytical), `apbs`, or `pbsa`. | `coulomb` |

### Performance, site selection, and TOML config

| Flag | Applies to | Description | Default |
|---|---|---|---|
| `--platform PLAT` | all three | OpenMM platform: `auto` (`CUDA` → `OpenCL` → `CPU`), `CUDA`, `OpenCL`, `CPU`, `Reference`. | `auto` |
| `-j`, `--threads VAL` | all three | OpenMM CPU threads: `auto` (up to 8 cores on CPU, 1 alongside GPU) or positive integer. | `auto` |
| `--rerank-each-step` / `--no-rerank-each-step` | all three | Re-rank remaining sites on the minimized structure after every step instead of planning upfront. Always enabled for `mix --order alternate`. | `False` |
| `--site-order PATH` | `cationize`, `anionize` | Custom modification order file (plain text, custom CSV, or saved `SITE_ORDER.csv`). | `None` |
| `--cationize-site-order PATH`, `--anionize-site-order PATH` | `mix` | Separate optional custom site-order files for the cationization and anionization streams in `mix`. | `None` |
| `--export-every-step` / `--no-export-every-step` | all three | Export and round-trip validate every individual modification step, not only requested target checkpoints. | `False` |
| `-v`, `--verbose` | all three | Enable debug-level logging. | `False` |
| `-c`, `--config PATH` | all three | Load run settings from a TOML file; explicit CLI flags (including `--no-*` booleans) override file values. | `None` |
| `--init-config PATH` | all three | Write an annotated TOML template to `PATH` and exit. | `None` |
| `--write-config PATH` | all three | Save resolved settings of the run to `PATH` (`OUTPUT/run.toml` is also saved automatically). | `None` |

### Advanced physics, ranking, and minimization options

| Flag | Applies to | Description | Default |
|---|---|---|---|
| `--probe-radius Å` | `cationize`, `anionize` | Probe radius for accessible sampling. | `1.369` (`cationize`), `1.4` (`anionize`) |
| `--cationize-probe-radius Å`, `--anionize-probe-radius Å` | `mix` | Mode-specific probe radii in `mix`. | `1.369`, `1.4` |
| `--sampling-spacing Å` | all three | Lattice spacing inside candidate sampling spheres. | `1.0` |
| `--sphere-radius Å` | all three | Sampling sphere radius around target functional groups. | `5.0` |
| `--temperature K` | `cationize`, `mix` | Temperature for Debye screening and Boltzmann weights. | `298.0` |
| `--solvent-dielectric VAL` | `cationize`, `mix` | Relative permittivity of bulk solvent. | `78.5` |
| `--salt M` | `cationize`, `mix` | Symmetric monovalent salt concentration. | `0.15` |
| `--solute-dielectric VAL` | `cationize`, `mix` | Interior solute dielectric (`apbs`/`pbsa` only). | `2.0` |
| `--pb-ion-radius Å` | `cationize`, `mix` | Stern ion exclusion radius (`apbs`/`pbsa` only). | `2.0` |
| `--pb-spacing Å` | `cationize`, `mix` | Maximum fine-grid spacing (`apbs`/`pbsa` only). | `0.75` |
| `--apbs PATH`, `--pbsa PATH` | `cationize`, `mix` | Explicit `apbs` or Amber `pbsa` executable path/name. | Auto-detected |
| `--pbsa-nonlinear` / `--no-pbsa-nonlinear` | `cationize`, `mix` | Solve nonlinear PB in `pbsa` instead of linear ICCG (unqualified on large proteins). | `False` |
| `--keep-maps` / `--no-keep-maps` | `cationize`, `mix` | Retain per-step APBS/PBSA `.dx` potential maps. | `False` |
| `--engine-executable PATH` | all three | Explicit serial Amber `sander` or `pmemd` executable path. | Auto-detected |
| `--restraint-k VAL` | all three | Harmonic restraint force constant, in `kcal/(mol Å²)`. | `10.0` |
| `--min-tolerance VAL` | all three | Vector-norm RMS force convergence tolerance, in `kcal/(mol Å)` (scaled by `1/√3` for OpenMM). | `0.1` |
| `--min-steps INT` | all three | Maximum minimizer iterations per step. | `20000` |
| `--beam-width INT` | all three | Steric 60° rotamer beam-search width per substitution. | `8` |

---

## 3. Custom site order files (`--site-order`)

Accepted in three formats (validated against the input topology before step 1):

1. **Plain-text list** (blank lines and `#` comments ignored):
   ```text
   # chain:residue[:side|terminal] (chain optional for single-chain inputs)
   A:56
   A:GLU60
   A:585:terminal
   ```
   For residues carrying two target groups of the same chemistry (C-terminal
   `ASP`/`GLU` in `cationize`, or N-terminal `LYS` in `anionize`), append
   `:side` or `:terminal` to disambiguate.
2. **Custom CSV:** requires a `residue` column plus optional `chain`,
   `residue_name`, `group` (`side` or `terminal`), and `step` columns.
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
├── COMPLETE.json             # Written only after all targets and round-trip checks pass
├── residue_templates/        # Hash-verified copies of the .lib, .frcmod, and manifest used
├── 0/                        # Native baseline checkpoint (0%)
│   ├── protein.pdb
│   ├── system.xml / state.json
│   └── exports/              # Requested Amber, OpenMM, and/or split GROMACS files
├── 25/  50/  75/  100/       # Requested cumulative checkpoints (hardlinked where identical)
└── steps/                    # Step-level checkpoints for verified resume
```

### Mixed runs (`mix`)

- **`--order alternate`:** writes `0/`, `steps/`, `alt_cat<C>_ani<A>/` (with
  `protein.pdb` and `exports/`), `MIX_SITE_ORDER.csv`, `MIX_COMPLETE.json`,
  `run.toml`, and `residue_templates/` (containing all three libraries:
  `cationize/`, `anionize/`, and `mixed/`).
- **`--order cationize-first` / `anionize-first`:** writes `stage1/` (full
  first-chemistry run), `stage2/` (second-chemistry run starting from the
  `stage1` OpenMM XML/JSON state), `MIX_COMPLETE.json`, `run.toml`, and
  `residue_templates/`.

### Resume guarantees

Re-running a command pointing `-o` at an existing incomplete directory verifies
the config fingerprint and SHA-256 hashes of every completed checkpoint before
resuming from the last verified step. Incompatible flags or modified input files
are rejected cleanly rather than silently mixing settings.

---

## 5. Export formats

Every requested checkpoint exports into `exports/`:

| Format | Files | Notes |
|---|---|---|
| **Amber** (`-f amber`) | `system.parm7`, `system.rst7`, `protein.lib`, `parameters.frcmod`, `ATOM_TYPES.csv`, `rebuild.in`, `rebuild.py` | Duplicate dihedral types are collapsed automatically. `system.parm7` is round-trip verified against OpenMM (including `ff19SB` CMAP). |
| **OpenMM** (`-f openmm`) | `system.xml`, `state.json`, `protein.pdb` | Direct load via `openmm.XmlSerializer.deserialize` + `state.json` coordinates. |
| **GROMACS** (`-f gromacs`) | `system.top`, `system.gro`, `forcefield.itp`, `protein.itp` | Split ITP layout using the `CP_` atom-type namespace so external ligand `.itp` files can be `#include`d cleanly without atom-type collisions. Preserves `ff19SB` CMAP grids. |

---

## 6. Re-assembling ligands, cofactors, and membranes

Because `supercharge-protein` modifies protein-only coordinates, strip ligands,
cofactors, waters, and ions before `prepare` (using `--restraint-atoms heavy` if
you want binding-pocket side chains anchored to crystal coordinates), then
combine the exported supercharged protein with your independently parameterized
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
