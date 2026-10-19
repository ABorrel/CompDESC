from rdkit import Chem

from .desc1d2d import (
    EStateGlobal,
    MQNs,
    basak,
    bcut,
    charge,
    connectivity,
    constitution,
    geary,
    kappa,
    moe,
    molproperty,
    moran,
    moreaubroto,
    morgan,
    topology,
)
from .desc3d import (
    autocorrelation3D,
    cpsa3D,
    geo3D,
    getaway3D,
    morse3D,
    rdf3D,
    whim3D,
)
from .knime import KNIME_NAMES

# Attribute name, calculator, and the dict whose key order is the public name list.
# Calculator order is the order combined into all2D / all3D.
_CALCULATORS_2D = (
    ("consti", constitution.GetConstitutional, constitution._constitutional),
    ("molprop", molproperty.GetMolecularProperty, molproperty._molProperty),
    ("topology", topology.GetTopology, topology._topology),
    ("connectivity", connectivity.GetConnectivity, connectivity._connectivity),
    ("kappa", kappa.GetKappa, kappa._kappa),
    ("bcut", bcut.GetBcut, bcut._bcut),
    ("basak", basak.Getbasak, basak._basak),
    ("estate", EStateGlobal.GetEState, EStateGlobal._EState),
    ("moreauBurto", moreaubroto.GetMBA, moreaubroto._MBA),
    ("moran", moran.GetMATS, moran._moran),
    ("geary", geary.GetGATS, geary._geary),
    ("charge", charge.GetCharge, charge._charge),
    ("moe", moe.GetMOE, moe._moe),
    ("morgan", morgan.GetMorgan, morgan._morgan),
    ("mqns", MQNs.GetMQNs, MQNs._mqn),
)

_KEYS_3D = (
    geo3D._geo3D,
    cpsa3D._cpsa3D,
    rdf3D._rdf3D,
    morse3D._morse3D,
    whim3D._whim3D,
    getaway3D._getaway3D,
    autocorrelation3D._autocorr3D,
)


def _bcut_names():
    # GetBcut emits eigenvalues from bcut*16 down to bcut*1.
    # The module dict lists them the other way, so the table follows GetBcut.
    if not hasattr(_bcut_names, "cached"):
        _bcut_names.cached = list(bcut.GetBcut(Chem.MolFromSmiles("C")))
    return _bcut_names.cached


def names_2d():
    names = []
    for attr, _calculator, keys in _CALCULATORS_2D:
        if attr == "bcut":
            names.extend(_bcut_names())
        else:
            names.extend(keys)
    return names


def names_3d():
    names = []
    for keys in _KEYS_3D:
        if keys is autocorrelation3D._autocorr3D:
            # The calculator stores one value per MORSE component.
            count = len(morse3D._morse3D)
            names.extend("AUTOCORR3D%d" % i for i in range(1, count + 1))
        else:
            names.extend(keys)
    return names


def descriptor_names(type_desc):
    names = []
    if type_desc in ("1D2D", "1D", "2D", "all"):
        names.extend(names_2d())
    if type_desc in ("3D", "all"):
        names.extend(names_3d())
    if type_desc == "KNIME":
        names.extend(KNIME_NAMES)
    return names


def compute_2d(mol):
    parts = []
    for attr, calculator, _keys in _CALCULATORS_2D:
        parts.append((attr, calculator(mol)))
    return parts


def compute_3d(coords, mol3d):
    # MORSE is computed once and reused by the autocorrelation descriptors.
    lmorse = morse3D.calcMorseVector(mol3d)
    return (
        ("geo3D", geo3D.GetGeo3D(coords, mol3d)),
        ("CPSA3D", cpsa3D.GetCPSA3D(coords)),
        ("rdf3D", rdf3D.GetRDF3D(mol3d)),
        ("morse3D", morse3D.GetMorse3D(mol3d, lmorse)),
        ("whim3D", whim3D.GetWHIM3D(mol3d)),
        ("getaway3D", getaway3D.GetGETAWAY3D(mol3d)),
        ("autocorr3D", autocorrelation3D.GetAUTOCORR3D(mol3d, lmorse)),
    )
