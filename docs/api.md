# Method reference

```python
import CompDesc

chem = CompDesc.CompDesc(input, prdesc, update=0, p_salts="")
```

`input` is a SMILES string, a CAS registry number, or a DTXSID. CAS and DTXSID values are looked up on the CompTox dashboard. `prdesc` is the directory where tables and structure files are written. It is concatenated as given, so include a trailing slash.

`update=0` reuses a descriptor table that is already on disk. `update=1` deletes that table and computes it again. `p_salts` is an optional path to an RDKit salt SMARTS file. An empty string uses RDKit's built-in salt list.

## Preparation

`prepChem()` standardizes the input. On success, `smi` is the canonical SMILES (`isomericSmiles=False`) and `mol` is the RDKit molecule. `err` is `0`.

On failure, `err` is `1` and `log` explains why. A disconnected mixture sets `isfrag` to `1` and stores the remaining SMILES in `smi`. Failure strings from preparation still start with `Error:` or `Mixture or fragment to check:`.

`generateInchiKey()` sets `inchi` and `inchikey`. `writeSMIClean()` writes `SMI/<inchikey>.smi`.

## Descriptors

`computeAll2D()` fills `all2D` and the family attributes (`consti`, `molprop`, `topology`, `connectivity`, `kappa`, `bcut`, `basak`, `estate`, `moreauBurto`, `moran`, `geary`, `charge`, `moe`, `morgan`, `mqns`).

`set3DChemical(psdf3D="", w=0)` embeds a 3D conformer with RDKit (`randomSeed=0xf00d`). `w=1` also writes an SDF. `computeAll3D()` fills `all3D` and `geo3D`, `CPSA3D`, `rdf3D`, `morse3D`, `whim3D`, `getaway3D`, `autocorr3D`.

`writeMatrix("2D")` or `writeMatrix("3D")` writes the two-line table. Values that cannot be computed stay the string `"NA"`. Most numeric 1D/2D values are rounded to 6 decimal places.

`getLdesc(typeDesc)` returns names in table order. `typeDesc` is `1D`, `2D`, `1D2D`, `3D`, `all`, or `KNIME`. `all` is the 2D names followed by the 3D names.

`convertDesc2DtoKnimeDesc()` replaces `all2D` with the KNIME column names. `AMW` is one of those names.

## Fingerprints

`computeFP(typeFP)` stores fingerprints on `d_FP`. `typeFP` is `Mol`, `MACCS`, `pairs`, `Torsion`, `Morgan`, or `All`.

`computeSimilarityFP(other, typeFP, typeMetric)` compares one fingerprint. Metrics are `Tanimoto`, `Dice`, `Cosine`, `Sokal`, `Russel`, `RogotGoldberg`, `Kulczynski`, `McConnaughey`, `Asymmetric`, `BraunBlanquet`, and `AllBit`. An unsupported pair returns `"NA"`.

## Depiction

`computePNG(prPNG="", bg="white")` writes a 500×500 PNG and an InChIKey `.smi` file. It returns the PNG path, or `"ERROR: PNG Generation"` after setting `err` to `1`. An existing PNG is returned as-is. `bg="white"` uses RDKit's standard drawer. Any other value uses the Cairo drawer with a clear background when that drawer imports. If Cairo is missing, the call returns the same error string.

`writeSDF(psdf, name)` appends the molecule to an SDF.
