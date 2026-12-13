# Cationization residue parameters

Bundled 32-state amidated-carboxyl RESP residue library for
`supercharge-protein`.

## Contents

- [Files in this library](#files-in-this-library)
- [Validation reference](#validation-reference)

## Files in this library

- `<NAME>.lib` / `<NAME>.json`: Amber OFF residue templates and atom-mapping
  metadata for all 32 states (`ASC`, `GLC`, `ASX`, `GLX`, the 24 C-terminal
  α-carboxyl states including `HDT`/`HPT`/`CXT`/`CMT`, C-terminal side-only
  `ASZ`/`GLZ`, and doubly modified C-terminal `ASD`/`GLD`).
- `cationize_torsions.frcmod`: dedicated `JC` atom type for the first
  ethylenediamine arm `CH₂` carrying the QM-fitted `C–N–JC–CT` (`tau1`) torsion
  (barrier `5.41` vs QM `5.26 kcal/mol`, RMSE `0.215 kcal/mol`) without altering
  native `PRO`/`HYP`.
- `cationized_residues.xml`: OpenMM `ff14SB` residue and `JC` torsion extension.
- `manifest.json` and `validation_summary.csv`: SHA-256 hashes, integer charge
  checks, and ESP relative RMS statistics (charged fitted states median `0.028`,
  range `0.015–0.063`; 5 neutral `q = 0` zwitterions PCM-refitted to `0.055–0.100`).

## Validation reference

See [`docs/PARAMETERS.md`](../../docs/PARAMETERS.md) for the full protocol and
`96/96` multi-force-field verification.
