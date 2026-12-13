# Residue parameters

This folder contains the bundled, validated **28-state succinylated-amine RESP
residue library** for `anionize-protein v1.0.0`:

- `NAME.lib` / `NAME.json`: Amber OFF residue templates and atom-mapping
  metadata for all 28 chemical states (`LSU`, `LSN`, `LSC`, `LYZ`, `LSB`, and
  the 23 N-terminal α-amine products including `PRZ`, `HDZ`/`HPZ`, and
  `CXZ`/`CMZ`).
- `anionize_torsions.frcmod`: Dedicated `ZC` atom type for succinylated lysine
  `CE` (`LSU`, `LSN`, `LSC`, `LSB`) carrying the QM-fitted `CT–ZC–N–C` (`tA`)
  torsion without altering native `PRO`/`HYP`/`PRZ`.
- `anionized_residues.xml`: OpenMM `ff14SB` residue and `ZC` torsion extension.
- `manifest.json` and `validation_summary.csv`: Source hashes, charge checks,
  and ESP relative RMS statistics (median `0.024`, range `0.013–0.042`).

See [`docs/PARAMETERS.md`](../docs/PARAMETERS.md) and
[`docs/VALIDATION.md`](../docs/VALIDATION.md) for the parameterization protocol
and multi-force-field verification.
