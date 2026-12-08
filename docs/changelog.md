# Changelog

## 2.0.1

- Basak information content is computed once per path order. SIC and CIC are derived from that value.
- CPSA counts the same sphere points in NumPy.
- The geometry descriptors that share a distance matrix build that matrix once.
- Descriptor names and values are unchanged.
- `CompDesc.functionToolbox.runOPERAFromStruct` is restored for callers that still import it. The other OPERA, PADEL, and CDK entry points stay removed.

## 2.0.0

- Package metadata lives in `pyproject.toml`. `setup.py` is gone.
- Descriptor code lives under `CompDesc.desc1d2d`, `CompDesc.desc3d`, and `CompDesc.prep`. The old top-level packages are not installed.
- `computeAll2D`, `computeAll3D`, and `getLdesc` share one registry, so the name lists cannot drift. `getLdesc` now follows the table: Burden names run from `bcutm16` down to `bcutm1`, and the autocorrelation list includes every `AUTOCORR3D` column the 3D table writes.
- `update` is honored. It was previously ignored and forced to `0`.
- `p_salts` is passed to salt removal. It was previously stored and ignored.
- PADEL, CDK, and OPERA are removed, including `computePADEL2DFPandCDK`, `computeOperaDesc`, `computeOPERAFromChem`, `computeOperaFromListSMI`, and the OPERA names in `getLdesc("all")`.
- `computePNG` draws with RDKit. `bg="white"` is a white 500×500 PNG. Any other `bg` uses the Cairo drawer when it is available.
- The unused OpenBabel converter is removed.

Descriptor names, prepared SMILES, and the two-line tab-separated tables are unchanged.

## Earlier history

Tested stack before 2.0.0: Python 3.12.4, pandas 2.2.2, SciPy 1.14.1, RDKit 2024.3.5, NumPy 2.1.0.

- 8-20-19: Init project
- 8-21-19: Update with RDKit for Python 3.6 constitution, molproperty
- 8-22-19: Update with RDKit for Python 3.6 topological
- 8-27-19: Update kappa, connectivity, bcut
- 8-30-19: Finish update for 1D and 2D descriptors
- 9-6-19: Update 3D descriptors and add OPERA and PADEL descriptors
- 9-7-19: Install molvs and add SMILES preparation to the class
- 9-10-19: Change table property to the native RDKit property
- 9-10-19: Update atomic property table and fix a cleaning bug
- 9-12-19: Fix a minor bug and speed up calculation
- 9-17-19: Change import and PNG file to the server version
- 11-6-19: Change the fingerprint XML path for the OPERA run
- 6-9-20: Change `getLdesc` to include OPERA descriptors
- 10-6-20: Add `salt.txt` and record the OS for molconvert
- 24-9-20: Create the CompDesc package
- 24-11-20: Add atomic properties
- 11-01-21: Add Molecular Quantum Numbers (MQN)
- 11-01-21: Add composition descriptors
- 13-04-21: Add an option to build a PNG without a background
- 20-05-21: Add fingerprints
- 24-06-21: Update OPERA 2.7 and test on Python 3.9
- 24-06-21: Fix InChIKey generation
- 21-11-22: Add Lipinski failure count. Version 1.0
- 21-11-22: Remove the molvs dependency and prepare SMILES with RDKit
- 21-11-22: Prepare mixtures
- 21-11-22: Version 1.0
- 21-11-22: Improve 3D generation and remove the Open Babel dependency
- 21-11-22: Reject a 3D conformer whose Z coordinates are all 0.0 (1.0.2)
- 21-11-22: Make SDF writing optional (1.0.3)
- 10-08-23: Include MQN names in `getLdesc` (1.0.4)
- 08-29-24: Fix `scipy.sum` after it was removed from SciPy
