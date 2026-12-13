# Bundled RESP and torsion parameter libraries

This directory ships both validated Amber-coherent residue libraries:

- **`parameters/cationize/`** (**32 states**): ethylenediamine carboxyl
  amidation templates (`ASC`, `GLC`, `ASX`, `GLX`, `ALT`–`CMT`, `ASZ`, `ASD`,
  `GLZ`, `GLD`), `cationized_residues.xml`, and `cationize_torsions.frcmod`
  defining the dedicated **`JC`** carbon type for the first ethylenediamine
  arm `CH₂`.
- **`parameters/anionize/`** (**28 states**): succinic anhydride amine
  succinylation templates (`LSU`, `LSN`, `LSC`, `LYZ`, `LSB`, `ALZ`–`CMZ`),
  `anionized_residues.xml`, and `anionize_torsions.frcmod` defining the
  dedicated **`ZC`** carbon type for succinylated lysine `CE`.

Both `JC` and `ZC` are verified unused across Amber 25 and OpenMM and mutually
distinct, leaving native `PRO`/`HYP` untouched and allowing both libraries to
coexist cleanly in the same simulation.
