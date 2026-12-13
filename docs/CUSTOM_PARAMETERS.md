# Custom Parameters & New Chemistries Guide

`supercharge-protein` lets you plug in **any custom carboxyl- or
amine-modifying chemistry** — such as hexamethylenediamine, DMAPA, spermine,
quaternary ammonium linkers, PEG-amines, or acetic/maleic/glutaric anhydride —
through `--parameters` **without editing Python code**.

This guide walks step-by-step through a complete, reproducible worked example
for a non-bundled residue — **neutral N-acetylated internal lysine (`LAC`,
`q = 0 e`, net shift `−1 e` per modified lysine)** — from quantum/semiempirical
input files all the way to `LAC.lib`, `manifest.json`, and running
`supercharge-protein`.

---

## 1. Worked example overview: N-acetyl-lysine (`LAC`)

Suppose you want to acetylate internal lysine side chains (`−NH₃⁺ →
−NH−C(=O)−CH₃`, formal charge `0 e`) instead of succinylating them with the
bundled `LSU` (`−1 e`) library.

The finished custom parameter folder needs just three files:

```text
my_acetyl_params/
├── LAC.lib                  # Amber OFF unit (head=N, tail=C, RESP/ABCG2 charges)
├── acetyl_torsions.frcmod   # Custom atom types, bonded/torsion terms, impropers, LJ
└── manifest.json            # Mode, metadata, allow_partial, and SHA-256 of LAC.lib
```

Because `manifest.json` supports **`"allow_partial": true`**, you do **not**
need to parameterize all 20 N-termini before testing `LAC`: the engine will
automatically target only internal `LYS` side chains and leave unparameterized
N termini unmodified.

---

## 2. Step 1 — Build the capped conformers (`ACE–LAC–NME`)

Build two starting geometries of the capped residue — **α-helical**
(`φ = −60°, ψ = −45°`) and **extended** (`φ = −150°, ψ = +150°`) — matching the
peptide context of the template you are creating:

| Context | Capped model | Fixed canonical cap charges |
|---|---|---|
| Internal (`LAC`) | `ACE`–`LAC`–`NME` | Amber `ACE` + `NME` |
| N-terminal | `RES`–`NME` | Amber `NME` |
| C-terminal | `ACE`–`RES` | Amber `ACE` |
| Disulfide-linked terminal Cys | `RES`–cap bonded to `ACE–CYX–NME` | Caps + `ACE–CYX–NME` partner |

### Atom naming rules

Keep every native Amber atom name intact so `supercharge-protein` can inherit
coordinates and preserve `ff19SB` backbone CMAP terms:

- **Retained native atoms:** `N`, `H`, `CA`, `HA`, `C`, `O`, `CB`, `HB2`,
  `HB3`, `CG`, `HG2`, `HG3`, `CD`, `HD2`, `HD3`, `CE`, `HE2`, `HE3`, `NZ`,
  `HZ` (amide H on `NZ`).
- **Added acetyl atoms:** `S1` (carbonyl `C`), `S2` (carbonyl `O`), `S3`
  (methyl `CT`), `HS31`, `HS32`, `HS33` (`HC`).

*(For a carboxyl modifier on Asp/Glu side chains, retain `N..CG, OD1` or
`N..CD, OE1` and remove `OD2`/`OE2`, attaching the new amide nitrogen `S1` to
`CG`/`CD`.)*

---

## 3. Step 2 — Generate partial charges (choose Gaussian 16, ORCA 6, or `ABCG2`/`AM1-BCC`)

### Option A — Gaussian 16 + AmberTools RESP

Create one input file per conformer (`lac_alpha.gjf`, `lac_extended.gjf`).
Freeze the backbone `(φ, ψ)` dihedrals and polar X–H bonds in `ModRedundant`
so each conformer keeps its backbone state during optimization:

```text
%nprocshared=8
%mem=8GB
%chk=lac_alpha.chk
#P HF/6-31G(d) Opt=(ModRedundant) Pop=MK IOp(6/33=2,6/42=6)

ACE-LAC-NME alpha conformer (HF/6-31G* opt + MK ESP)

0 1
C   -3.120  1.450  0.210   ! ACE CH3
...                        ! remaining ACE, LAC, and NME coordinates

D 5 7 9 15 F               ! freeze phi (C_ACE - N - CA - C)
D 7 9 15 17 F              ! freeze psi (N - CA - C - N_NME)
B 7 8 F                    ! freeze amide N-H
B 27 28 F                  ! freeze side-chain NZ-HZ

```

*(For neutral zwitterions carrying both `+1` and `−1` arms, use a `--Link1--`
job: Link 1 runs `#P HF/6-31G(d) SCRF=(PCM,Solvent=Water) Opt=(ModRedundant)`
with trans-frozen tail dihedrals `180°`; Link 2 runs `#P HF/6-31G(d)
Geom=AllCheck Guess=Read Pop=MK IOp(6/33=2,6/42=6)`.)*

Run Gaussian 16 on both conformers, extract the Merz–Kollman ESP grids, and
perform a two-stage multi-conformer RESP fit with canonical `ACE`/`NME` cap
charges fixed in `fixed_caps.dat`:

```sh
g16 < lac_alpha.gjf    > lac_alpha.log
g16 < lac_extended.gjf > lac_extended.log

espgen -i lac_alpha.log    -o alpha.esp
espgen -i lac_extended.log -o extended.esp
cat alpha.esp extended.esp > all.esp

# fixed_caps.dat pins every ACE and NME atom to its standard Amber charge:
#   CHARGE  -0.36620000  1  C001
#   ...
respgen -i model.ac -o stage1.in -f resp1 -n 2 -a fixed_caps.dat
resp -O -i stage1.in -o stage1.out -p stage1.pch -t stage1.chg -e all.esp

respgen -i model.ac -o stage2.in -f resp2 -n 2 -a fixed_caps.dat
resp -O -i stage2.in -o stage2.out -p stage2.pch -q stage1.chg -t stage2.chg -e all.esp
```

Verify that both conformer charge blocks match (`≤ 2 × 10⁻⁶ e`), cap charges
did not drift, and the central `LAC` atoms sum to `0.000000 e` (within
`3 × 10⁻⁵ e`). Write the resulting Stage 2 charges onto the central `LAC` atoms
in `lac_fitted.mol2` (stripping `ACE` and `NME`).

---

### Option B — ORCA 6 + Multiwfn / AmberTools RESP (free for academics)

Create `lac_alpha.inp` (and identically `lac_extended.inp`):

```text
! HF 6-31G(d) TightOpt KeepDens
%pal nprocs 8 end
%maxcore 1000
%geom Constraints
  { D 4 6 8 14 C }    # 0-based atom indices: freeze phi
  { D 6 8 14 16 C }   # 0-based atom indices: freeze psi
  { B 6 7 C }         # freeze amide N-H
  { B 26 27 C }       # freeze side-chain NZ-HZ
end end
* xyz 0 1
C   -3.120  1.450  0.210
...
*
```

*(For neutral zwitterions, add `CPCM(Water)` in the optimization step, then run
a single-point `! HF 6-31G(d) KeepDens` on the optimized `.xyz`.)*

Run ORCA 6, convert `.gbw` to Molden format, and fit multi-conformer RESP with
fixed `ACE`/`NME` caps (via **Multiwfn** `7 → 18` or by exporting the
Merz–Kollman ESP grid to Amber `.esp` and running `respgen`/`resp` as in
Option A):

```sh
orca lac_alpha.inp    > lac_alpha.out
orca lac_extended.inp > lac_extended.out
orca_2mkl lac_alpha    -molden
orca_2mkl lac_extended -molden
# Then export MK ESP grids in Multiwfn (or fit multi-conformer RESP with fixed ACE/NME caps)
# and save the central LAC residue (without ACE/NME) as lac_fitted.mol2
```

For a relaxed SMD-water torsion scan of a new linker dihedral in ORCA 6:

```text
! wB97X-D3BJ def2-TZVPD TightOpt CPCM
%pal nprocs 8 end
%cpcm
  smd true
  SMDsolvent "water"
end
%geom Scan
  D 18 21 24 26 = 0, 345, 24    # 0° to 345° in 15° steps
end end
* xyz 0 1
...
*
```

---

### Option C — Fast no-QM route: `ABCG2` or `AM1-BCC` (AmberTools `antechamber`)

For rapid prototyping without QM software, use **`ABCG2`** (`-c abcg2` in
AmberTools 24/25, recommended over legacy `AM1-BCC` `-c bcc`):

```sh
# 1. Assign ABCG2 (or AM1-BCC with -c bcc) charges on capped ACE-LAC-NME
antechamber -i ace_lac_nme.mol2 -fi mol2 -o ace_lac_nme_abcg2.mol2 -fo mol2 \
  -c abcg2 -nc 0 -at gaff2 -rn LAC

# 2. Generate any missing GAFF2 bonded/torsion parameters
parmchk2 -i ace_lac_nme_abcg2.mol2 -f mol2 -o gaff2_missing.frcmod -s gaff2
```

Then prepare the central `lac_fitted.mol2` (without `ACE`/`NME`):

1. **Restore canonical Amber backbone types and charges** on `N`, `H`, `CA`,
   `HA`, `C`, `O` (from standard Amber `LYS`) so peptide bonds and `ff19SB`
   CMAP matching stay consistent with the host protein force field.
2. **Enforce exact integer charge (`0.000000 e`):** absorb the small
   cap-removal residual `Δq` (`~0.01–0.05 e`) onto the linker boundary carbon
   (`CE` or `S1`).
3. **Include any lowercase GAFF2 atom types** referenced in `lac_fitted.mol2`
   (their `MASS`, `BOND`, `ANGLE`, `DIHE`, `IMPROPER`, `NONB` rows) inside your
   folder's `.frcmod` file, or map standard linker atoms to Amber protein types
   plus one dedicated custom type (see Step 3).

---

## 4. Step 3 — What to do after parameterization: build `.frcmod`, `.lib`, and `manifest.json`

Once you have `lac_fitted.mol2` (containing only the central `LAC` residue with
its final charges and atom types), follow these four concrete steps to turn it
into a ready-to-run `--parameters` folder.

### 3.1 Write your `.frcmod` (for any custom atom types or fitted torsions)

If your modified residue uses a custom atom type (for example `XA` on `CE` so
the linker `CT–XA–N–C` torsion does not alter native `PRO`/`HYP` `CT–CT–N–C`),
put it in `my_acetyl_params/acetyl_torsions.frcmod`:

```text
Custom acetyl-lysine CE carbon type (XA)
MASS
XA 12.01  0.878         custom sp3 CH2 alpha to acetyl amide N

BOND
XA-CT  310.0    1.526
XA-N   337.0    1.449
XA-H1  340.0    1.090

ANGLE
CT-XA-N    80.0    109.70
CT-XA-H1   50.0    109.50
N -XA-H1   50.0    109.50
H1-XA-H1   35.0    109.50
XA-N -C    50.0    121.90
XA-N -H    50.0    118.04
CT-CT-XA   40.0    109.50
HC-CT-XA   50.0    109.50

DIHE
X -CT-XA-X   9    1.400     0.000    3.0
X -XA-N -X   6    0.000     0.000    2.0
CT-CT-CT-XA  1    0.180     0.000   -3.0
CT-CT-CT-XA  1    0.250   180.000   -2.0
CT-CT-CT-XA  1    0.200   180.000    1.0
HC-CT-CT-XA  1    0.160     0.000    3.0
CT-XA-N -C   1    0.233   180.000   -1.0
CT-XA-N -C   1    0.128     0.000   -2.0
CT-XA-N -C   1    0.126     0.000    3.0

IMPROPER
XA-C -N -H         1.100   180.000    2.0

NONB
XA   1.9080  0.1094
```

`supercharge-protein` automatically loads every `*.frcmod` in your parameter
directory (`MASS`, `BOND`, `ANGLE`, `DIHE`, `IMPROPER`, `NONB`) into OpenMM
(`ff14SB`, `ff19SB` with CMAP, `ff99SBildn`), Amber, and GROMACS exports.
Supported custom-type elements are `H`, `C`, `N`, `O`, `F`, `P`, `S`, `Cl`,
`Br`, and `I`.

### 3.2 Export `LAC.lib` with Amber `tleap` (setting `head` and `tail`)

Run `tleap -f build_lac_lib.in` to convert `lac_fitted.mol2` into an Amber OFF
library with peptide connection atoms (`head = N`, `tail = C`):

```text
# build_lac_lib.in
source leaprc.protein.ff14SB
loadamberparams my_acetyl_params/acetyl_torsions.frcmod

LAC = loadmol2 lac_fitted.mol2
set LAC name "LAC"
set LAC head LAC.1.N
set LAC tail LAC.1.C
set LAC.1 restype protein
set LAC.1 connect0 LAC.1.N
set LAC.1 connect1 LAC.1.C
# For N-terminal templates omit head/connect0; for C-terminal omit tail/connect1.

check LAC
saveoff LAC my_acetyl_params/LAC.lib

# Immediately verify a capped peptide builds cleanly with Errors = 0:
pep = sequence { ACE LAC PRO NME }
saveamberparm pep check_lac.parm7 check_lac.rst7
quit
```

Confirm `tleap` finishes with `Errors = 0` and exact integer charge (`0.000000`).

### 3.3 Fix `elmnt = -1` (if needed) and generate `manifest.json` with SHA-256

When `tleap` writes a `.lib` file containing a custom atom type (like `XA`), it
may set `elmnt = -1` in `!entry.LAC.unit.atoms`. Fix any `-1` atomic numbers
first, then compute `library_sha256` and write `my_acetyl_params/manifest.json`:

```python
import hashlib, json, re
from pathlib import Path

lib_dir = Path("my_acetyl_params")
lib_path = lib_dir / "LAC.lib"

# 1. Fix any elmnt = -1 written by tleap for custom types (example: XA -> carbon Z=6)
custom_z = {"XA": 6}
lines = []
in_atoms = False
for line in lib_path.read_text(encoding="utf-8").splitlines():
    if line.startswith("!entry."):
        in_atoms = line.startswith("!entry.LAC.unit.atoms ")
    elif in_atoms:
        m = re.match(r'^(\s*"[^"]+"\s+"([^"]+)"\s+\d+\s+\d+\s+\d+\s+\d+\s+)(-?\d+)(\s+.*)$', line)
        if m and int(m.group(3)) <= 0 and m.group(2) in custom_z:
            line = f"{m.group(1)}{custom_z[m.group(2)]}{m.group(4)}"
    lines.append(line)
lib_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

# 2. Compute SHA-256 and write manifest.json
digest = hashlib.sha256(lib_path.read_bytes()).hexdigest()
manifest = {
    "schema": 1,
    "mode": "anionize",              # "anionize" targets Lys/N-term; "cationize" targets Asp/Glu/C-term
    "forcefield": "ff14SB-compatible",
    "custom_chemistry": True,
    "allow_partial": True,           # skip unparameterized N-termini cleanly
    "templates": [
        {
            "name": "LAC",
            "parent": "LYS",
            "context": "internal",   # "internal", "n_terminal", or "c_terminal"
            "modified_groups": ["side"],
            "formal_charge": 0,
            "source_unit": "LYS",
            "disulfide": False,
            "status": "RESP_capped_Amber_and_OpenMM_validated",
            "charge_e": 0.0,
            "library_sha256": digest,
        }
    ],
}
(lib_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
```

Optional per-template fields in `manifest.json`:
- `"fixed_ions": [{"atom": "N6", "kind": "amine", "charge": 1}]` (or
  `"kind": "carboxylate", "charge": -1`) if your custom modifier introduces a
  primary amine (`N31`) or carboxylate (`OCO`) that PROPKA should verify and
  hold fixed. Omit `"fixed_ions"` for neutral (`LAC`, PEG), tertiary,
  quaternary, or sulfonate modifiers.
- `"added_atoms": ["S1", "S2", "S3"]` to declare non-native heavy atoms for
  PROPKA `HETATM` burial context explicitly (auto-detected if omitted).

---

## 5. Step 4 — Run `supercharge-protein` with your custom chemistry

Point `--parameters` at `my_acetyl_params/` directly from the CLI:

```sh
supercharge-protein anionize \
  -i prepared/protein.pdb \
  -o out_acetylated \
  --parameters my_acetyl_params \
  -p 25 50 100 \
  --force-field ff19SB \
  -f amber openmm gromacs
```

Or store it in a reusable TOML file (`run_acetyl.toml`):

```toml
[input]
pdb = "prepared/protein.pdb"
parameters = "my_acetyl_params"

[output]
directory = "out_acetylated"
percentages = [25, 50, 100]
formats = ["amber", "openmm", "gromacs"]

[chemistry]
force_field = "ff19SB"
protonation = "propka"
ph = 7.4
```

```sh
supercharge-protein anionize -c run_acetyl.toml
```

### What to verify in the output

1. **`out_acetylated/SITE_ORDER.csv`:** confirms only internal `LYS` sites
   were targeted (`LAC`), skipping unparameterized N termini cleanly.
2. **`out_acetylated/100/protein.pdb` & `exports/`:** contains `LAC` residues,
   net formal charge shifted by `−1 e` per modified lysine, and round-trip
   verified `system.parm7`/`system.rst7`, `system.xml`/`state.json` (with
   `ff19SB` CMAP preserved), and split GROMACS `forcefield.itp`/`protein.itp`.
3. **`out_acetylated/residue_templates/`:** stores hash-verified portable
   copies of your `LAC.lib`, `acetyl_torsions.frcmod`, and `manifest.json`.
4. **Explicit-water dipeptide MD (recommended for new chemistries/torsions):**
   before large production campaigns, run replicate explicit-water MD
   (`TIP3P` with `ff14SB`, `OPC` with `ff19SB`) on `ACE–LAC–NME` vs native
   `ACE–LYS–NME` to verify stable backbone `(φ, ψ)` and side-chain rotamer
   distributions.
