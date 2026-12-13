# Bundled RESP and torsion parameter libraries

This directory ships all 63 validated Amber-coherent residue templates in three
mutually compatible libraries.

## Contents

- [Included libraries](#included-libraries)
- [Atom-type compatibility](#atom-type-compatibility)

## Included libraries

- [`cationize/`](cationize/README.md) (32 states): ethylenediamine carboxyl
  amidation templates (`ASC`, `GLC`, `ASX`, `GLX`, `ALT`–`CMT`, `ASZ`, `ASD`,
  `GLZ`, `GLD`), `cationized_residues.xml`, and `cationize_torsions.frcmod`
  defining the dedicated `JC` carbon type for the first ethylenediamine arm
  `CH₂`.
- [`anionize/`](anionize/README.md) (28 states): succinic anhydride amine
  succinylation templates (`LSU`, `LSN`, `LSC`, `LYZ`, `LSB`, `ALZ`–`CMZ`),
  `anionized_residues.xml`, and `anionize_torsions.frcmod` defining the
  dedicated `ZC` carbon type for succinylated lysine `CE`.
- [`mixed/`](mixed/README.md) (3 states): doubly modified bivalent terminal
  templates (`ASM` N-term `ASP`, `GLM` N-term `GLU`, `LYM` C-term `LYS`; net
  charge `0 e`) combining both `JC` and `ZC` cleanly.

## Atom-type compatibility

Both `JC` and `ZC` are verified unused across all 429 Amber 25 and OpenMM atom
types, leaving native `PRO`/`HYP` untouched and allowing all 63 templates to
coexist in one topology. See [`docs/PARAMETERS.md`](../docs/PARAMETERS.md) for
full QM/RESP provenance, torsion benchmarks, and `189/189` multi-force-field
validation.
