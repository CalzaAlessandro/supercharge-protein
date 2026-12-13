# Custom Parameters & New Chemistries Guide

`supercharge-protein` lets you use **any custom carboxyl- or amine-modifying
chemistry** — such as hexamethylenediamine, DMAPA, spermine, quaternary
ammonium linkers, PEG-amines, or acetic/maleic/glutaric anhydride — via
`--parameters` **without editing Python code**.

This guide is a complete, self-contained walkthrough for a non-bundled residue
(**neutral N-acetylated internal lysine, `LAC`, `q = 0 e`, charge shift
`−1 e`/site**) showing every file, command, and check from starting structure
to a working `supercharge-protein` run.

---

## 1. Overview of the finished custom library

When you finish, your custom folder contains just three files:

```text
my_acetyl_params/
├── LAC.lib                  # Amber OFF unit (head=N, tail=C, fitted charges)
├── acetyl_torsions.frcmod   # Custom atom types / GAFF2 terms / fitted dihedrals
└── manifest.json            # Generated automatically by `supercharge-protein pack-library`
```

With `--allow-partial`, you only need to parameterize the residue states you
actually want to modify (for example internal `LYS` side chains only); all
unparameterized sites (such as N termini) are skipped cleanly.

---

## 2. Step 1 — Build the capped conformers (`ACE–LAC–NME`)

Build two starting conformations of the modified residue — **α-helical**
(`φ = −60°, ψ = −45°`) and **extended** (`φ = −150°, ψ = +150°`) — in a
molecular editor (Avogadro, PyMOL, ChimeraX, or RDKit) and save the capped
structure as `ace_lac_nme.mol2` (atom names, coordinates, bond connectivity).

Match the capping to the residue context:

| Residue context | Capped model to build | Charges held fixed during RESP |
|---|---|---|
| Internal (`LAC`, `ASC`, `GLC`) | `ACE`–`RES`–`NME` | Canonical Amber `ACE` + `NME` |
| N-terminal (`ALZ`, `ASX`, `ASM`) | `RES`–`NME` | Canonical Amber `NME` |
| C-terminal (`ALT`, `LSC`, `LYM`) | `ACE`–`RES` | Canonical Amber `ACE` |
| Terminal Cys in a disulfide bridge (`CYX`) | Cap the modified Cys (`ACE–CXT` for C-term, or `CXZ–NME` for N-term) and bond its `SG` atom via an explicit `SG–SG` bond to a complete neutral `ACE–CYX–NME` partner residue | Canonical `ACE`/`NME` caps + every atom of the `ACE–CYX–NME` partner |

### Atom names and Amber atom types that MUST stay unchanged

To preserve peptide connectivity, coordinate inheritance (`builder.py`), and
Amber `ff14SB` / `ff19SB` (including backbone CMAP) / `ff99SBildn` integrity,
keep the native backbone and unmodified side-chain names and Amber atom types
intact:

| Mode & target | Must stay canonical (names & Amber `ff14SB` types) | Atoms changed at the reaction site | Your custom modifier atoms |
|---|---|---|---|
| **Anionization** (`Lys` side chain, e.g. `LAC`) | Backbone `N` (`N`), `H` (`H`), `CA` (`CX`), `HA` (`H1`), `C` (`C`), `O` (`O`); unmodified aliphatic chain `CB`, `CG`, `CD` (`CT` + `HC` hydrogens) | `NZ` changes from `N3` to amide `N` (with one `HZ` of type `H`); `CE` uses `CT` or a dedicated custom carbon type (e.g. `XA`) | Any unique 1–4 char names attached to `NZ` (for `LAC`: `S1`, `S2`, `S3`, `HS31`, `HS32`, `HS33`) |
| **Anionization** (N-terminal α-amine) | Backbone `CA` (`CX`), `HA` (`H1`), `C` (`C`), `O` (`O`) + entire native side chain (original names & Amber types) | N-terminal `N` changes from `N3` to amide `N` (with one `H` of type `H`; for `Pro`, ring `N` becomes `N` with no `H` and ring `CD` stays `CT`) | Any unique 1–4 char names attached to `N` (e.g. `T1`, `T2`, …) |
| **Cationization** (`Asp`/`Glu` side chain) | Backbone `N` (`N`), `H` (`H`), `CA` (`CX`), `HA` (`H1`), `C` (`C`), `O` (`O`); aliphatic chain `CB` (`2C`/`CT`), `CG` (`2C`/`CT` on `Glu`) | Remove `OD2`/`OE2`; reacted carbonyl `CG`/`CD` and `OD1`/`OE1` change from carboxylate `CO`/`O2` to amide `C`/`O` | Any unique 1–4 char names attached to `CG`/`CD` (e.g. `S1` amide `N`, `S2` custom/carbon type, …) |
| **Cationization** (C-terminal α-carboxyl) | Backbone `N` (`N`), `H` (`H`), `CA` (`CX`), `HA` (`H1`) + entire native side chain (original names & Amber types) | Remove `OXT`; C-terminal `C` and `O` change from carboxylate `C`/`O2` to amide `C`/`O` | Any unique 1–4 char names attached to `C` (e.g. `T1`, `T2`, …) |

---

## 3. Step 2 — Derive partial charges (Gaussian 16, ORCA 6, or `ABCG2`/`AM1-BCC`)

Choose **one** of the three complete routes below depending on what software you
have installed. Every route starts from your capped `ace_lac_nme.mol2` and ends
with `lac_fitted.mol2` (containing only the central `LAC` residue with final
charges summing to an exact integer).

### Canonical Amber `ff14SB` cap charges (used by Routes A and B)

| Cap residue | Atom | Amber type | Canonical charge, e |
|---|---|---|---:|
| `ACE` | `HH31`, `HH32`, `HH33` | `HC` | `+0.1123` each |
| `ACE` | `CH3` | `CT` | `−0.3662` |
| `ACE` | `C` | `C` | `+0.5972` |
| `ACE` | `O` | `O` | `−0.5679` |
| `NME` | `N` | `N` | `−0.4157` |
| `NME` | `H` | `H` | `+0.2719` |
| `NME` | `CH3` | `CT` | `−0.1490` |
| `NME` | `HH31`, `HH32`, `HH33` | `H1` | `+0.0976` each |

*(Each cap sums to `0.0000 e`.)*

---

### Route A — Gaussian 16 + AmberTools RESP

#### A1. Prepare Gaussian inputs (`lac_alpha.gjf` and `lac_extended.gjf`)

Use the exact same atom order as `ace_lac_nme.mol2`. Freeze `(φ, ψ)` and polar
X–H bonds with `Opt=(ModRedundant)` (1-based atom indices):

```text
%nprocshared=8
%mem=8GB
%chk=lac_alpha.chk
#P HF/6-31G(d) Opt=(ModRedundant) Pop=MK IOp(6/33=2,6/42=6)

ACE-LAC-NME alpha conformer

0 1
H   -4.010  1.890  0.120   ! atom 1: ACE HH31
C   -3.120  1.450  0.210   ! atom 2: ACE CH3
...                        ! remaining ACE, LAC, and NME coordinates

D 5 7 9 15 F               ! freeze phi (C_ACE - N - CA - C)
D 7 9 15 17 F              ! freeze psi (N - CA - C - N_NME)
B 7 8 F                    ! freeze backbone N-H
B 27 28 F                  ! freeze side-chain NZ-HZ

```

**Special case — neutral zwitterions (`q = 0` carrying both `+1` and `−1`
arms):** gas-phase optimization collapses opposite charges into a salt bridge.
Use a single two-link `--Link1--` input file (`zwitterion_alpha.gjf`) where
Link 1 optimizes in PCM water with trans-frozen tails (`180°`) and Link 2 reads
the optimized geometry from the checkpoint to compute the gas-phase MK ESP:

```text
%nprocshared=8
%mem=8GB
%chk=zwitterion_alpha.chk
#P HF/6-31G(d) SCRF=(PCM,Solvent=Water) Opt=(ModRedundant)

Zwitterion Link 1: PCM-water geometry optimization with trans-frozen tail

0 1
C   ...
...

D 5 7 9 15 F               ! freeze backbone phi
D 7 9 15 17 F              ! freeze backbone psi
D 19 22 25 28 180.0 F      ! freeze linker tail dihedral in trans (180 deg)
B 7 8 F                    ! freeze polar X-H bonds

--Link1--
%nprocshared=8
%mem=8GB
%chk=zwitterion_alpha.chk
#P HF/6-31G(d) Geom=AllCheck Guess=Read Pop=MK IOp(6/33=2,6/42=6)

```

#### A2. Generate `model.ac`, `fixed_caps.dat`, and run two-stage RESP

Every file needed by `respgen`/`resp` is created directly from
`ace_lac_nme.mol2` and your two Gaussian logs:

```sh
# 1. Run Gaussian 16 on both conformers
g16 < lac_alpha.gjf    > lac_alpha.log
g16 < lac_extended.gjf > lac_extended.log

# 2. Extract Merz-Kollman ESP grids and concatenate both conformers
espgen -i lac_alpha.log    -o alpha.esp
espgen -i lac_extended.log -o extended.esp
cat alpha.esp extended.esp > all.esp

# 3. Create model.ac from ace_lac_nme.mol2 (atom order MUST match the Gaussian logs!)
antechamber -i ace_lac_nme.mol2 -fi mol2 -o model.ac -fo ac -nc 0 -at amber -pf y
```

Create `fixed_caps.dat` pinning every `ACE` and `NME` atom (1-based index and
atom name from `model.ac`) to its canonical `ff14SB` charge from the table
above:

```text
CHARGE  0.11230000    1  HH31
CHARGE -0.36620000    2  CH3
CHARGE  0.11230000    3  HH32
CHARGE  0.11230000    4  HH33
CHARGE  0.59720000    5  C
CHARGE -0.56790000    6  O
CHARGE -0.41570000   33  N
CHARGE  0.27190000   34  H
CHARGE -0.14900000   35  CH3
CHARGE  0.09760000   36  HH31
CHARGE  0.09760000   37  HH32
CHARGE  0.09760000   38  HH33
```

Now run two-stage multi-conformer RESP (`-n 2` = 2 conformers) and write the
central residue to `lac_fitted.mol2`:

```sh
# 4. Stage 1 (heavy-atom hyperbolic restraint) and Stage 2 (CH2/CH3 equivalence)
respgen -i model.ac -o stage1.in -f resp1 -n 2 -a fixed_caps.dat
resp -O -i stage1.in -o stage1.out -p stage1.pch -t stage1.chg -e all.esp

respgen -i model.ac -o stage2.in -f resp2 -n 2 -a fixed_caps.dat
resp -O -i stage2.in -o stage2.out -p stage2.pch -q stage1.chg -t stage2.chg -e all.esp

# 5. Extract conformer-1 charges (first N_atoms values in stage2.chg) onto model.ac -> fitted_capped.mol2
python3 -c '
from pathlib import Path
vals = Path("stage2.chg").read_text().split()
n = len(vals) // 2
Path("stage2_conf1.chg").write_text("\n".join(vals[:n]) + "\n")
'
antechamber -i model.ac -fi ac -o fitted_capped.mol2 -fo mol2 -c rc -cf stage2_conf1.chg -pf y

# 6. Strip ACE and NME caps to produce lac_fitted.mol2 (central residue only)
python3 -c '
import parmed as pmd
s = pmd.load_file("fitted_capped.mol2")
central = s[":LAC"]
print("LAC atoms:", len(central.atoms), "charge sum:", round(sum(a.charge for a in central.atoms), 6))
central.save("lac_fitted.mol2", overwrite=True)
'
```

Confirm the printed charge sum is `0.000000` (within `3 × 10⁻⁵ e`).

---

### Route B — ORCA 6 + Multiwfn / AmberTools RESP (no Gaussian license)

#### B1. Run ORCA 6 geometry optimization on both conformers

Create `lac_alpha.inp` (and `lac_extended.inp` with extended coordinates; ORCA
uses **0-based** atom indices in `%geom Constraints`):

```text
! HF 6-31G(d) TightOpt KeepDens
%pal nprocs 8 end
%maxcore 1000
%geom Constraints
  { D 4 6 8 14 C }    # freeze phi (0-based indices)
  { D 6 8 14 16 C }   # freeze psi
  { B 6 7 C }         # freeze backbone N-H
  { B 26 27 C }       # freeze side-chain NZ-HZ
end end
* xyz 0 1
H   -4.010  1.890  0.120
C   -3.120  1.450  0.210
...
*
```

*(For neutral zwitterions, run Step 1 with `! HF 6-31G(d) CPCM(Water) TightOpt`
and trans-frozen tail `{ D 18 21 24 27 180.0 C }`, then run a second gas-phase
single-point file `! HF 6-31G(d) KeepDens` reading `* xyzfile 0 1
zwitterion_alpha.xyz`.)*

Run ORCA 6 and convert `.gbw` to Molden wavefunctions:

```sh
orca lac_alpha.inp    > lac_alpha.out
orca lac_extended.inp > lac_extended.out
orca_2mkl lac_alpha    -molden
orca_2mkl lac_extended -molden
```

#### B2. Fit two-conformer RESP with fixed `ACE`/`NME` caps in Multiwfn

Create a Multiwfn conformer list `confs.txt`:

```text
lac_alpha.molden.input 0.5
lac_extended.molden.input 0.5
```

And a cap-charge constraint file `chgcons.txt` (1-based indices matching
`ace_lac_nme.mol2`, canonical `ff14SB` cap charges):

```text
1 0.1123
2 -0.3662
3 0.1123
4 0.1123
5 0.5972
6 -0.5679
33 -0.4157
34 0.2719
35 -0.1490
36 0.0976
37 0.0976
38 0.0976
```

Run Multiwfn (free binary) to compute standard two-stage Merz–Kollman RESP
charges (`7 → 18 → 6` load `chgcons.txt`, `5` load `confs.txt`, `1` start
two-stage RESP), saving `lac_alpha.chg` (columns: `element x y z charge`).
Transfer the fitted charges onto `ace_lac_nme.mol2` and strip `ACE`/`NME`:

```sh
python3 -c '
from pathlib import Path
import parmed as pmd

charges = [float(line.split()[4]) for line in Path("lac_alpha.chg").read_text().splitlines() if line.strip()]
s = pmd.load_file("ace_lac_nme.mol2")
assert len(charges) == len(s.atoms)
for atom, q in zip(s.atoms, charges):
    atom.charge = q
central = s[":LAC"]
print("LAC atoms:", len(central.atoms), "charge sum:", round(sum(a.charge for a in central.atoms), 6))
central.save("lac_fitted.mol2", overwrite=True)
'
```

*(Alternatively, export the MK grid from Multiwfn to Amber `.esp` format and
run `respgen`/`resp` exactly as in Route A2.)*

---

### Route C — Fast no-QM route: `ABCG2` or `AM1-BCC` (AmberTools `antechamber`)

When QM software is unavailable or you want a rapid prototype in seconds, use
**`ABCG2`** (`-c abcg2` in AmberTools 24/25, recommended over legacy `AM1-BCC`
`-c bcc`):

```sh
# 1. Assign ABCG2 (or AM1-BCC with -c bcc) charges and GAFF2 atom types on capped ACE-LAC-NME
antechamber -i ace_lac_nme.mol2 -fi mol2 -o ace_lac_nme_abcg2.mol2 -fo mol2 \
  -c abcg2 -nc 0 -at gaff2 -rn LAC -pf y
```

Now strip `ACE`/`NME`, restore canonical Amber `ff14SB` backbone atom types and
charges (`N`, `H`, `CA`, `HA`, `C`, `O`) so peptide bonds and `ff19SB` CMAP
stay valid, and absorb the small cap-removal residual `Δq` onto the linker
boundary atom (`CE`) so `LAC` sums to exactly `0.000000 e`:

```sh
python3 -c '
import parmed as pmd

# Canonical ff14SB internal LYS backbone (type, charge)
BACKBONE = {
    "N":  ("N",  -0.3479),
    "H":  ("H",   0.2747),
    "CA": ("CX", -0.2400),
    "HA": ("H1",  0.1426),
    "C":  ("C",   0.7341),
    "O":  ("O",  -0.5894),
}
TARGET_CHARGE = 0.0
ABSORB_ATOM = "CE"   # linker attachment carbon receiving small cap-removal residual

s = pmd.load_file("ace_lac_nme_abcg2.mol2")
central = s[":LAC"]
for atom in central.atoms:
    if atom.name in BACKBONE:
        atom.type, atom.charge = BACKBONE[atom.name]
delta = sum(a.charge for a in central.atoms) - TARGET_CHARGE
absorb = next(a for a in central.atoms if a.name == ABSORB_ATOM)
absorb.charge -= delta
print(f"Residual absorbed on {ABSORB_ATOM}: {-delta:+.6f} e; final charge: {sum(a.charge for a in central.atoms):+.6f} e")
central.save("lac_fitted.mol2", overwrite=True)
'
```

*(For an `ASP` or `GLU` side-chain modifier, replace `BACKBONE` with canonical
`ff14SB` `ASP`/`GLU` backbone charges: `N −0.5163`, `H +0.2936`, `CA +0.0381`
[`+0.0397` for `GLU`], `HA +0.0880` [`+0.1105` for `GLU`], `C +0.5366`,
`O −0.5819`, and absorb `Δq` onto `CG`/`CD`.)*

---

## 4. Step 3 — Build `.frcmod`, `.lib`, and `manifest.json`

Create the output folder `mkdir -p my_acetyl_params`.

### 3.1 Derive your `.frcmod` file (two ways)

#### Method 1 — Automatic parameter generation with `parmchk2` (fastest, works for GAFF2 or Amber types)

If `lac_fitted.mol2` uses lowercase GAFF2 atom types (from Route C) or standard
Amber types, run `parmchk2` with **`-a Y`** so it writes **every** `MASS`,
`BOND`, `ANGLE`, `DIHE`, `IMPROPER`, and `NONB` row needed by OpenMM:

```sh
# For GAFF2 atom types on the custom arm (Route C):
parmchk2 -i lac_fitted.mol2 -f mol2 -o my_acetyl_params/acetyl_torsions.frcmod -s gaff2 -a Y

# Or if all atoms use uppercase Amber protein types:
parmchk2 -i lac_fitted.mol2 -f mol2 -o my_acetyl_params/acetyl_torsions.frcmod -s amber -a Y
```

Inspect the generated `.frcmod`:
- Delete any rows whose types are already standard `ff14SB` protein types
  (`N`, `H`, `CX`, `H1`, `C`, `O`) if you only want the custom/GAFF2 rows.
- Check for lines tagged `ATTN, need revision` (high penalty scores) — those
  indicate a missing dihedral/angle that should be verified or fitted by QM
  (Method 2).

#### Method 2 — Dedicated Amber-native custom atom type + QM torsion fit (publication grade)

When you keep standard Amber protein types (`N`, `H`, `C`, `O`, `CT`, `H1`,
`HC`) on your new linker, assigning `CT` to an aliphatic `CH₂` next to an amide
nitrogen triggers Amber's legacy proline/backbone `CT–CT–N–C` barrier. Never
overwrite `CT–CT–N–C` globally (that would corrupt native `PRO`/`HYP`). Instead:

1. Pick an unused two-character atom type (for example `XA` on `CE`; check it
   does not collide with Amber types, `JC`, or `ZC`).
2. Copy `CT`'s `MASS`, `BOND`, `ANGLE`, generic `DIHE`, and `NONB` entries from
   `$AMBERHOME/dat/leap/parm/parm10.dat` into
   `my_acetyl_params/acetyl_torsions.frcmod`, replacing `CT` with `XA`.
3. Run a relaxed 1D torsion scan across `0°–345°` (15° steps) on a minimal
   capped linker model in SMD water:
   - **ORCA 6:**
     ```text
     ! wB97X-D3BJ def2-TZVPD TightOpt CPCM
     %pal nprocs 8 end
     %cpcm
       smd true
       SMDsolvent "water"
     end
     %geom Scan
       D 18 21 24 26 = 0, 345, 24
     end end
     * xyz 0 1
     ...
     *
     ```
     Extract the 24 relaxed energies from `scan.relaxscanact.dat`.
   - **Gaussian 16:** `#P wB97XD/6-311++G(d,p) SCRF=(SMD,Solvent=Water)
     Opt=ModRedundant` with `D 19 22 25 27 S 24 15.0`.
4. Evaluate relaxed MM GBn2 energies on the same 24 torsion angles with
   `CT–XA–N–C` set to `0`, fit `V₁, V₂, V₃` (Fourier cosine series) to
   `E_QM(φ) − E_MM(φ; V=0)`, and place those three lines in the `DIHE` section:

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

### 3.2 Export `LAC.lib` with `tleap`

Create `build_lac_lib.in` and run `tleap -f build_lac_lib.in`:

```text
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

# Sanity-check a capped peptide containing native PRO:
pep = sequence { ACE LAC PRO NME }
saveamberparm pep check_lac.parm7 check_lac.rst7
quit
```

Confirm `tleap` exits with `Errors = 0`.

### 3.3 Generate `manifest.json` and verify in one command (`pack-library`)

Run `supercharge-protein pack-library` on your folder — it automatically fixes
any `elmnt = -1` left by `tleap` for custom types (reading `MASS` from your
`*.frcmod`), checks that every `.lib` matches its declared integer formal
charge, computes SHA-256 hashes, writes `manifest.json`, and verifies that
OpenMM `ff14SB` compiles your library cleanly:

```sh
supercharge-protein pack-library \
  --dir my_acetyl_params \
  --mode anionize \
  --template LAC:LYS:internal:side:0 \
  --allow-partial
```

Each `--template` follows `NAME:PARENT:CONTEXT:GROUPS:CHARGE` (repeat
`--template` if your folder contains multiple residues, e.g. both `ASP` and
`GLU`):

| Field | Meaning | Examples |
|---|---|---|
| `NAME` | Your 3-character residue name (`<NAME>.lib`) | `LAC`, `AMD`, `DMP` |
| `PARENT` | Native Amber parent residue | `LYS`, `ASP`, `GLU`, `ALA`, `CYX` |
| `CONTEXT` | Peptide position | `internal`, `n_terminal`, `c_terminal` |
| `GROUPS` | Modified group(s) | `side`, `terminal`, or `side+terminal` |
| `CHARGE` | Exact integer formal charge | `0`, `+1`, `-1`, `+2`, `-2` |

If your custom modifier introduces a primary amine (`N31`) or carboxylate
(`OCO`) that PROPKA should validate and hold fixed, add
`--fixed-ion NAME:ATOM:amine:+1` or `--fixed-ion NAME:ATOM:carboxylate:-1`
(omit for neutral, tertiary, quaternary, or sulfonate modifiers).

Expected output:

```text
Library packed: PASS (1 template(s): LAC; mode=anionize; allow_partial=True; fixed_elements=1; openmm_ff14SB=OK)
Manifest written: .../my_acetyl_params/manifest.json
```

---

## 5. Step 4 — Run `supercharge-protein` with your new chemistry

Pass `--parameters my_acetyl_params` directly on the CLI:

```sh
supercharge-protein anionize \
  -i prepared/protein.pdb \
  -o out_acetylated \
  --parameters my_acetyl_params \
  -p 25 50 100 \
  --force-field ff19SB \
  -f amber openmm gromacs
```

Or save it in a portable TOML file (`run_acetyl.toml`) and run
`supercharge-protein anionize -c run_acetyl.toml`:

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

### Post-run checklist

1. **`out_acetylated/SITE_ORDER.csv`:** confirms only internal `LYS` sites were
   modified (`LAC`), skipping unparameterized N termini cleanly.
2. **`out_acetylated/100/protein.pdb` & `exports/`:** contains `LAC` residues,
   net formal charge shifted by `−1 e` per modified lysine, and round-trip
   verified Amber (`system.parm7`/`system.rst7`), OpenMM (`system.xml` with
   `ff19SB` CMAP/`state.json`), and split GROMACS
   (`forcefield.itp`/`protein.itp`).
3. **`out_acetylated/residue_templates/`:** stores hash-verified copies of
   `LAC.lib`, `acetyl_torsions.frcmod`, and `manifest.json`.
4. **Explicit-water dipeptide MD (recommended before production campaigns):**
   run replicate explicit-water MD (`TIP3P` with `ff14SB`, `OPC` with `ff19SB`)
   on `ACE–LAC–NME` vs native `ACE–LYS–NME` to verify stable backbone `(φ, ψ)`
   and side-chain rotamer distributions.
