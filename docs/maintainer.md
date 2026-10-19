# Maintainer notes

The public interface is the `CompDesc` class. Callers and the class-level tests use that class. Descriptor modules stay behind it.

```
CompDesc/
  chemical.py      class CompDesc
  prep.py          SMILES, CAS, and DTXSID preparation
  registry.py      ordered 2D and 3D calculators
  io.py            folders, tables, and SDF coordinates
  fingerprints.py
  knime.py         KNIME names and the rename map
  desc1d2d/        1D/2D calculators, unchanged math
  desc3d/          3D calculators, unchanged math
```

`CompDesc/__init__.py` exports the class only. `from CompDesc.CompDesc import CompDesc` still works because `CompDesc.py` re-exports it.

## Add a 2D descriptor family

1. Add the module under `CompDesc/desc1d2d/`. Follow the existing pattern: a dict of name to function, and one `Get...` function that returns a dict in that order.
2. Add one tuple to `_CALCULATORS_2D` in `registry.py`: attribute name, getter, and the name dict. That order is the order of `all2D` and of `getLdesc("2D")`.
3. Extend `tests/data/golden_descriptors.json` with `python tests/test_descriptor_values.py --write-golden` only when the new values are intentional, then review the diff.

Do not rename existing descriptor keys. Those names are the file format.

## Add a 3D descriptor family

Add the getter to `compute_3d()` and its name dict to `_KEYS_3D`, in the same position. `compute_3d()` returns `(attribute, values)` pairs. The attribute is stored on the instance (`self.geo3D`, and so on).

## Tests

```bash
python -m pytest
```

`tests/test_chemical.py` checks preparation, table layout, cache refresh, KNIME names, fingerprints, and PNG output.

`tests/test_descriptor_values.py` compares every descriptor value for a few molecules with `tests/data/golden_descriptors.json`. Those numbers depend on the RDKit build recorded in the changelog.
