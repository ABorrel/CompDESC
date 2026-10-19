# Descriptor families

Names and values are the public output. The functions inside each module are not a stable interface.

## 1D and 2D

Computed by `computeAll2D()`, in this order:

| Family attribute | Module | Examples |
| --- | --- | --- |
| `consti` | `constitution` | `CCount`, `NCount`, `RingCount`, `LipinskiFail` |
| `molprop` | `molproperty` | `MolWt`, `MolLogP`, `qed` |
| `topology` | `topology` | `Weiner`, `BertzCT`, `BalabanJ` |
| `connectivity` | `connectivity` | `Chi0`, `Chiv1` |
| `kappa` | `kappa` | `skappa1`, `HallKierAlpha` |
| `bcut` | `bcut` | `bcutm1` |
| `basak` | `basak` | `IC0`, `SIC1`, `CIC0` |
| `estate` | `EStateGlobal` | `MaxEStateIndex` |
| `moreauBurto` | `moreaubroto` | `MBAm1` |
| `moran` | `moran` | `MATSm1` |
| `geary` | `geary` | `GATSm1` |
| `charge` | `charge` | `Qmax`, `SPP` |
| `moe` | `moe` | `TPSA`, `SlogP_VSA1`, `PEOE_VSA1` |
| `morgan` | `morgan` | `FpDensityMorgan1` |
| `mqns` | `MQNs` | `MQN1` … `MQN42` |

`getLdesc("2D")` is this name list. `getLdesc("KNIME")` is the renamed subset used by `convertDesc2DtoKnimeDesc()`.

## 3D

Computed by `computeAll3D()` after `set3DChemical()`, in this order:

| Family attribute | Module | Examples |
| --- | --- | --- |
| `geo3D` | `geo3D` | `W3D`, `PMI1`, radius of gyration |
| `CPSA3D` | `cpsa3D` | `ASA`, `PNSA1`, `FPSA1` |
| `rdf3D` | `rdf3D` | `RDF1` … |
| `morse3D` | `morse3D` | `MORSE1` … |
| `whim3D` | `whim3D` | `WHIM1` … |
| `getaway3D` | `getaway3D` | `GETAWAY1` … |
| `autocorr3D` | `autocorrelation3D` | `AUTOCORR3D1` … |

The MORSE vector is calculated once and reused for the autocorrelation descriptors. Missing 3D values are the string `"NA"`.
