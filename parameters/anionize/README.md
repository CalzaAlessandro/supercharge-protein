# Anionization residue parameters

Bundled 28-state succinylated-amine RESP residue library for
`supercharge-protein`.

## Contents

- [Files in this library](#files-in-this-library)
- [Validation reference](#validation-reference)

## Files in this library

- `<NAME>.lib` / `<NAME>.json`: Amber OFF residue templates and atom-mapping
  metadata for all 28 states (`LSU`, `LSN`, `LSC`, `LYZ`, `LSB`, and the 23
  N-terminal α-amine products including `PRZ`, `HDZ`/`HPZ`, and `CXZ`/`CMZ`).
- `anionize_torsions.frcmod`: dedicated `ZC` atom type for succinylated lysine
  `CE` (`LSU`, `LSN`, `LSC`, `LSB`) carrying the QM-fitted `CT–ZC–N–C` (`tA`)
  torsion (barrier `5.67` vs QM `5.63 kcal/mol`, RMSE `0.094 kcal/mol`) without
  altering native `PRO`/`HYP`/`PRZ`.
- `anionized_residues.xml`: OpenMM `ff14SB` residue and `ZC` torsion extension.
- `manifest.json` and `validation_summary.csv`: SHA-256 hashes, integer charge
  checks, and ESP relative RMS statistics (median `0.024`, range `0.013–0.042`).

## Validation reference

See [`docs/PARAMETERS.md`](../../docs/PARAMETERS.md) for the full protocol and
`84/84` multi-force-field verification.
