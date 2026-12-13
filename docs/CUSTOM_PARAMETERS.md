# Custom Parameters & New Chemistries Guide

`supercharge-protein` lets you replace the bundled ethylenediamine (`cationize`)
or succinic anhydride (`anionize`) libraries with **any custom carboxyl- or
amine-modifying chemistry** — for example hexamethylenediamine, DMAPA,
spermine, quaternary ammonium linkers, PEG-amines, acetic/maleic/glutaric
anhydride, or sulfonate modifiers — **without editing Python code**.

This guide covers:
1. How `--parameters` loads custom chemistries (including partial libraries).
2. Why Amber-coherent parameterization uses `HF/6-31G(d)` for RESP charges and
   dispersion-corrected DFT in SMD water for torsions.
3. Step-by-step parameterization with **Gaussian 16**, **ORCA 6** (free for
   academics), or **AmberTools `ABCG2` / `AM1-BCC`** (no QM needed).

---

## 1. Plugging any custom chemistry into `--parameters`

Pass your custom directory on the CLI or under `[input]` in a TOML config:

```sh
# Custom carboxyl-targeting reagent (Asp/Glu side chains and/or C termini)
supercharge-protein cationize -i prepared/protein.pdb -o out_custom \
  --parameters my_dmapa_params -f amber openmm gromacs

# Custom amine-targeting reagent (Lys side chains and/or N termini)
supercharge-protein anionize -i prepared/protein.pdb -o out_acetyl \
  --parameters my_acetyl_params -f amber openmm gromacs

# Mix two custom chemistries (or override only one side)
supercharge-protein mix -i prepared/protein.pdb -o out_mix \
  --cationize 25 --anionize 25 \
  --cationize-parameters my_dmapa_params \
  --anionize-parameters  my_acetyl_params
```

### What the engine handles automatically

- **Arbitrary 3-letter residue names & formal charges:** Any valid 3-character
  alphanumeric residue code (`LAC`, `DMP`, `SPM`, `MAL`, `PEG`, …) and any
  integer `formal_charge` (`+3`, `+2`, `+1`, `0`, `−1`, `−2`, …) declared in
  `manifest.json` works seamlessly.
- **Partial libraries (`"allow_partial": true`):** You do **not** need to
  parameterize all 20 N- or C-termini before testing a new reagent. Set
  `"allow_partial": true` in `manifest.json` to restrict candidate selection
  strictly to the `(parent, context, modified_groups)` entries you supply (for
  instance, only internal `LYS` side chains for acetylation, or only internal
  `ASP`/`GLU` side chains for DMAPA amidation). When `"allow_partial"` is
  omitted or `false`, missing sites fail loudly with a clear diagnostic.
- **Chemistry-agnostic grafting & steric search:** `builder.py` grafts any
  connected new arm rigidly onto its retained attachment atom (`CG`, `CD`, `C`,
  `NZ`, or `N`), and `_rotatable_bonds` discovers all non-ring, non-amide
  rotatable single bonds automatically from the covalent graph.
- **Dynamic `*.frcmod` injection:** Every `*.frcmod` in your parameter folder
  (`MASS`, `BOND`, `ANGLE`, `DIHE`, `IMPROPER`, `NONB`) is loaded into OpenMM
  (`ff14SB`, `ff19SB` preserving backbone CMAP, `ff99SBildn`), Amber, and split
  GROMACS exports. Supported elements include `H`, `C`, `N`, `O`, `F`, `P`,
  `S`, `Cl`, `Br`, and `I` (covering standard Amber and GAFF2 atom types).
- **PROPKA compatibility:** For custom-chemistry residues, all added heavy
  atoms are passed to PROPKA as `HETATM` steric/desolvation context while
  native protein titratable groups (`HIS`, `ASP`, `GLU`, `LYS`, `CYS`) are
  audited normally. If your reagent introduces a generic primary amine (`N31`)
  or carboxylate (`OCO`) that PROPKA should track as a fixed ion center, declare
  it via `"fixed_ions"` in `manifest.json`; neutral, tertiary, quaternary, or
  sulfonate modifiers need no `"fixed_ions"` entry.

### Required directory contract

```text
my_custom_params/
├── manifest.json            # Required: mode, custom flags, template metadata, SHA-256
├── LAC.lib                  # Required: Amber OFF unit (one file per template)
├── ...
└── custom_terms.frcmod      # Optional: custom atom types, bonds, angles, dihedrals, impropers, LJ
```

Example `manifest.json` for a custom partial library (neutral N-acetyl-lysine
`LAC`, targeting internal `LYS` side chains only):

```json
{
  "schema": 1,
  "mode": "anionize",
  "forcefield": "ff14SB-compatible",
  "custom_chemistry": true,
  "allow_partial": true,
  "templates": [
    {
      "name": "LAC",
      "parent": "LYS",
      "context": "internal",
      "modified_groups": ["side"],
      "formal_charge": 0,
      "source_unit": "LYS",
      "disulfide": false,
      "status": "RESP_capped_Amber_and_OpenMM_validated",
      "charge_e": 0.0,
      "library_sha256": "<64-hex-sha256-of-LAC.lib>"
    }
  ]
}
```

Optional per-template fields for custom chemistries:
- `"fixed_ions": [{"atom": "N6", "kind": "amine", "charge": 1}]` (or
  `"kind": "carboxylate", "charge": -1`) to enforce fixed PROPKA `N31`/`OCO`
  ion centers.
- `"added_atoms": ["S1", "S2", "S3"]` to explicitly declare non-native heavy
  atoms for PROPKA `HETATM` classification (auto-detected if omitted).

> **Important `tleap` OFF pitfall (`elmnt`):** When Amber `tleap` writes a
> `.lib` unit containing a custom atom type, it may set `elmnt = -1` in
> `!entry.<NAME>.unit.atoms`. Always ensure every atom has its true atomic
> number (`1`, `6`, `7`, `8`, `9`, `15`, `16`, …) before computing
> `library_sha256`.

---

## 2. Why charges use `HF/6-31G(d)` while torsions use DFT-SMD (Amber coherence)

Using two different quantum levels for partial charges and torsional profiles
is **not** an inconsistency — it is the foundational design of the Amber
protein force-field family (`ff94` → `ff99SB` → `ff14SB` → `ff19SB`):

1. **RESP charges (`HF/6-31G(d)` gas-phase ESP):** Hartree–Fock with `6-31G(d)`
   systematically overestimates gas-phase molecular dipoles by `~10–15%`. In
   non-polarizable fixed-charge force fields (`TIP3P`/`OPC`), that systematic
   overpolarization intentionally mimics condensed-phase aqueous polarization.
   Fitting gas-phase ESP charges with DFT or MP2 would **underpolarize** the
   modified residue relative to the surrounding `ff14SB`/`ff19SB` protein.
   (For neutral `q = 0` zwitterions such as `AST`, `GLT`, `ASM`, `GLM`, `LYM`,
   optimizing geometry in PCM water before evaluating the gas-phase
   `HF/6-31G(d)` ESP prevents artificial vacuum salt-bridge collapse while
   retaining Amber's exact charge scale.)
2. **Torsion profiles (`ωB97X-D/6-311++G(d,p)` in SMD water):** Hartree–Fock
   omits electron correlation and dispersion, producing `1–3 kcal/mol` errors
   on rotational barriers and conformational energies. Amber `ff14SB` therefore
   fitted torsions against correlated `MP2/6-31G(d)` energies, and `ff19SB`
   advanced to `MP2/aug-cc-pVTZ` in **continuum water** specifically to avoid
   gas-phase intramolecular H-bond artifacts on polar/charged residues.
   `ωB97X-D/6-311++G(d,p)` with SMD water matches correlated conformational
   benchmarks within `< 0.5 kcal/mol` while keeping charged linkers properly
   solvated.

---

## 3. Parameterization workflows (Gaussian 16, ORCA 6, or `ABCG2` / `AM1-BCC`)

### Common Step 0 — Build context-matched capped conformers

For every modified residue state, build two starting conformations (**α-like**
`φ = −60°, ψ = −45°` and **extended** `φ = −150°, ψ = +150°`) capped to match
its peptide context:

| Context | Capped model | Fixed canonical charges |
|---|---|---|
| Internal | `ACE`–residue–`NME` | Amber `ACE` + `NME` |
| N-terminal | residue–`NME` | Amber `NME` |
| C-terminal | `ACE`–residue | Amber `ACE` |
| Disulfide-linked terminal Cys | residue–cap bonded to `ACE–CYX–NME` | Caps + `ACE–CYX–NME` partner |

Keep canonical Amber backbone atom names (`N`, `H`, `CA`, `HA`, `C`, `O`) and
retained side-chain names (`CB`, `CG`, `CD`, `CE`, `NZ`, etc.) unchanged so
`builder.py` inherits coordinates cleanly and `ff19SB` CMAP matching stays
intact.

---

### Route A — Gaussian 16 + AmberTools RESP (reference Amber standard)

1. **Optimization & Merz–Kollman ESP:**
   - *Charged states (`q ≠ 0`):*
     ```text
     #P HF/6-31G(d) Opt=(ModRedundant) Pop=MK IOp(6/33=2,6/42=6)
     ```
     Freeze backbone torsions and polar X–H bonds in the `ModRedundant` block.
   - *Neutral zwitterions (`q = 0` with opposite-charge arms):* use `--Link1--`
     with PCM water optimization + trans-frozen tails (`180°`) in Link 1
     (`#P HF/6-31G(d) SCRF=(PCM,Solvent=Water) Opt=(ModRedundant)`) and
     gas-phase ESP in Link 2 (`#P HF/6-31G(d) Geom=AllCheck Guess=Read Pop=MK
     IOp(6/33=2,6/42=6)`).
2. **Two-stage multi-conformer RESP:** Extract `.esp` with `espgen`, freeze cap
   charges in `fixed_caps.dat`, and run `respgen`/`resp` (Stage 1 `qwt = 0.0005`
   heavy atoms; Stage 2 `qwt = 0.001` `CH₂`/`CH₃` equivalence across both
   conformers). Confirm integer charge within `3 × 10⁻⁵ e` and ESP RRMS
   `< 0.30`.
3. **Custom torsion scan (if introducing a new linker bond/type):** Run a
   relaxed 1D scan every 15° (`0°–360°`) on a minimal capped linker model at
   `ωB97X-D/6-311++G(d,p) SCRF=(SMD,Solvent=Water)`, then fit `V₁, V₂, V₃`
   against `E_QM − E_MM(V=0)` in GBn2 using a collision-free two-character atom
   type in `custom_terms.frcmod` (never overwrite native `CT–CT–N–C`).

For refitting existing catalog states with Gaussian 16 + RDKit
(`pip install 'supercharge-protein[parameterization]'`), the bundled helpers
`supercharge_protein.models`, `supercharge_protein.resp.fit`,
`supercharge_protein.parameter_serial.run_serial`, and
`supercharge_protein.parameter_validation.validate` automate this pipeline.

---

### Route B — Free QM with ORCA 6 + Multiwfn / AmberTools RESP (no Gaussian license)

ORCA 6 is free for academic use and reproduces the exact same Amber-coherent
`HF/6-31G(d)` RESP and SMD DFT torsion protocol:

1. **Conformer geometry optimization (`alpha` and `extended`):**
   ```text
   ! HF 6-31G(d) TightOpt
   %geom Constraints
     { D <C_ACE> <N> <CA> <C> C }   # freeze phi
     { D <N> <CA> <C> <N_NME> C }   # freeze psi
   end end
   * xyz <charge> 1
   ...
   *
   ```
   For neutral zwitterions (`q = 0`), add `CPCM(Water)` during optimization
   (freezing trans tail dihedrals), then run a single-point gas-phase `! HF
   6-31G(d) KeepDens` calculation on the optimized `.xyz`.
2. **Merz–Kollman / Connolly ESP grid & two-stage RESP:**
   - Option B1 (**Multiwfn**, free): convert ORCA `.gbw` → `.molden.input` via
     `orca_2mkl job -molden`, then use Multiwfn's RESP module (`7 → 18`) with
     Merz–Kollman shells and two-conformer equivalence, or export the MK ESP
     grid to Amber `.esp` format and run AmberTools `respgen`/`resp` with
     `fixed_caps.dat` exactly as in Route A.
   - Option B2 (**Psi4 + `resp`**, open source): run `HF/6-31G(d)` in Psi4 on
     the ORCA-optimized conformers and pass the MK grid to `resp` / `pyRESP`
     with fixed `ACE`/`NME` cap charges.
3. **Relaxed SMD torsion scan in ORCA 6:**
   ```text
   ! wB97X-D3BJ def2-TZVPD TightOpt CPCM
   %cpcm
     smd true
     SMDsolvent "water"
   end
   %geom Scan
     D <a1> <a2> <a3> <a4> = 0, 345, 24
   end end
   ```
   Fit `V₁, V₂, V₃` against relaxed OpenMM GBn2 energies and write a
   collision-free custom atom type into `custom_terms.frcmod`.

---

### Route C — Fast no-QM route: `ABCG2` or `AM1-BCC` (AmberTools `antechamber`)

When QM software is unavailable or you want to prototype a new modifier in
minutes, AmberTools `antechamber` can generate semiempirical charges and GAFF2
bonded parameters directly:

- **`ABCG2` (`-c abcg2`, AmberTools 24/25 — recommended over `AM1-BCC`):**
  Modern GAFF2-calibrated bond-charge-correction model with substantially better
  hydration free energies than legacy `AM1-BCC`, still at negligible CPU cost.
- **`AM1-BCC` (`-c bcc`):** Widely available fallback in older AmberTools.

```sh
# 1. Generate ABCG2 (or AM1-BCC) charges + GAFF2 atom types on capped ACE-RES-NME
antechamber -i capped_res.mol2 -fi mol2 -o capped_abcg2.mol2 -fo mol2 \
  -c abcg2 -nc <total_charge> -at gaff2 -rn RES

# 2. Generate missing bonded/torsion parameters
parmchk2 -i capped_abcg2.mol2 -f mol2 -o custom_terms.frcmod -s gaff2
```

#### Critical Amber protein-coherence rules for `ABCG2` / `AM1-BCC`

Because `ABCG2` and `AM1-BCC` are calibrated for small molecules rather than
peptide backbones:

1. **Keep the peptide backbone Amber-native:** After stripping `ACE`/`NME`,
   restore canonical `ff14SB` atom types (`N`, `H`, `CX`/`CT`, `H1`, `C`, `O`)
   and backbone charges on `N`, `H`, `CA`, `HA`, `C`, `O` (plus unmodified
   parent side-chain atoms if desired) so `ff19SB` backbone CMAP matching and
   peptide electrostatics remain intact.
2. **Enforce exact integer residue charge:** Absorb the small cap-removal
   residual (`Δq`, typically `0.01–0.05 e`) onto the linker attachment carbon
   (e.g. `CB`/`CE`/`S1`) so the central residue sums to its exact integer
   `formal_charge`.
3. **Include all GAFF2 types used in `.lib` inside `custom_terms.frcmod`:**
   Because OpenMM loads `ff14SB`/`ff19SB` (not `gaff2.xml`) as the host
   protein force field, copy the `MASS`, `BOND`, `ANGLE`, `DIHE`, `IMPROPER`,
   and `NONB` entries for every lowercase GAFF2 atom type present in your `.lib`
   into `custom_terms.frcmod` inside your `--parameters` folder (or map
   standard linker atoms to Amber protein types + one custom type for any
   non-standard torsion).
4. **Recommended usage tier:** Use `ABCG2`/`AM1-BCC` for fast screening and
   exploratory modeling; switch to Route A (Gaussian 16) or Route B (ORCA 6)
   `HF/6-31G(d)` RESP + SMD DFT torsion validation for publication-grade
   production MD.

---

## 4. Verification checklist before production

1. **Unit OFF check:** Verify every atom in `<NAME>.lib` has a valid atomic
   number (`elmnt > 0`), exact integer total charge, and matching SHA-256 in
   `manifest.json`.
2. **Standalone `tleap` check:** Load `leaprc.protein.ff14SB`, your
   `*.frcmod`, and `<NAME>.lib`, build `ACE–<NAME>–NME` (or terminal) plus a
   chimeric peptide with `PRO`, and confirm `Errors = 0`.
3. **End-to-end `supercharge-protein` smoke test:** Run your `--parameters`
   folder on a short peptide across `ff14SB` and `ff19SB` with
   `-f amber openmm gromacs` and verify clean PROPKA output, finite energies,
   preserved `ff19SB` CMAP terms, and exact net charge shift.
4. **Explicit-water dipeptide MD (recommended for new chemistries/torsions):**
   Compare Ramachandran `(φ, ψ)` and linker dihedral populations in explicit
   water (`TIP3P`/`OPC`) against the unmodified parent residue and QM scan.
