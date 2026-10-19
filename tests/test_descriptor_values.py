import json
import unittest
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem

from CompDesc.io import parseSDFfor3DdescComputation
from CompDesc.desc1d2d import (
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
from CompDesc.desc3d import (
    autocorrelation3D,
    cpsa3D,
    geo3D,
    getaway3D,
    morse3D,
    rdf3D,
    whim3D,
)

GOLDEN_PATH = Path(__file__).resolve().parent / "data" / "golden_descriptors.json"

MOLECULES = {
    "cysteine": "N=C(O)[C@@H](N)CS",
    "aspirin": "CC(=O)Oc1ccccc1C(=O)O",
    "benzene": "c1ccccc1",
    "mercury": "O=S(=O)(O)c1ccc([Hg])cc1",
    "peptide": (
        "CC(=O)N[C@H](CSSC[C@H](N)C(=O)O)C(=O)N[C@H](C)C(=O)N"
        "[C@H](CCCNC(=N)N)C(=O)N[C@H](CCCNC(=N)N)C(=O)N[C@H]"
        "(CCCNC(=N)N)C(=O)N[C@H](C)C(=O)N[C@H](CCCNC(=N)N)C(N)=O"
    ),
}

MOLECULES_3D = ("cysteine", "aspirin")


def _canon(value):
    if hasattr(value, "item") and not isinstance(value, (str, bytes)):
        value = value.item()
    if isinstance(value, str):
        return "s:" + value
    if isinstance(value, bool):
        return "b:" + str(value)
    if isinstance(value, int):
        return "i:" + str(value)
    if isinstance(value, float):
        return "f:" + format(value, ".17g")
    raise TypeError("unsupported descriptor value %r (%s)" % (value, type(value)))


def _canon_block(descriptors):
    return {key: _canon(descriptors[key]) for key in descriptors}


def compute_2d(smiles):
    mol = Chem.MolFromSmiles(smiles)
    return {
        "constitution": constitution.GetConstitutional(mol),
        "molproperty": molproperty.GetMolecularProperty(mol),
        "topology": topology.GetTopology(mol),
        "connectivity": connectivity.GetConnectivity(mol),
        "kappa": kappa.GetKappa(mol),
        "bcut": bcut.GetBcut(mol),
        "basak": basak.Getbasak(mol),
        "estate": EStateGlobal.GetEState(mol),
        "moreaubroto": moreaubroto.GetMBA(mol),
        "moran": moran.GetMATS(mol),
        "geary": geary.GetGATS(mol),
        "charge": charge.GetCharge(mol),
        "moe": moe.GetMOE(mol),
        "morgan": morgan.GetMorgan(mol),
        "mqns": MQNs.GetMQNs(mol),
    }


def compute_3d(smiles):
    mol = Chem.MolFromSmiles(smiles)
    mol_h = Chem.AddHs(mol)
    embed_error = AllChem.EmbedMolecule(mol_h, randomSeed=0xf00d)
    if embed_error != 0 or mol_h.GetNumConformers() < 1:
        raise RuntimeError("3D embedding failed for %s (error %s)" % (smiles, embed_error))
    coords = parseSDFfor3DdescComputation(Chem.MolToMolBlock(mol_h))
    return {
        "geo3D": geo3D.GetGeo3D(coords, mol_h),
        "morse3D": morse3D.GetMorse3D(mol_h),
        "whim3D": whim3D.GetWHIM3D(mol_h),
        "rdf3D": rdf3D.GetRDF3D(mol_h),
        "getaway3D": getaway3D.GetGETAWAY3D(mol_h),
        "autocorr3D": autocorrelation3D.GetAUTOCORR3D(mol_h),
        "cpsa3D": cpsa3D.GetCPSA3D(coords),
    }


def snapshot():
    data = {"2d": {}, "3d": {}}
    for name, smiles in MOLECULES.items():
        data["2d"][name] = {
            family: _canon_block(values) for family, values in compute_2d(smiles).items()
        }
    for name in MOLECULES_3D:
        data["3d"][name] = {
            family: _canon_block(values) for family, values in compute_3d(MOLECULES[name]).items()
        }
    return data


def _compare_block(test_case, expected, actual, label):
    test_case.assertEqual(set(expected), set(actual), label)
    for key in expected:
        got = _canon(actual[key])
        test_case.assertEqual(expected[key], got, "%s[%s]" % (label, key))


class TestDescriptorValues(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with GOLDEN_PATH.open() as handle:
            cls.golden = json.load(handle)

    def test_2d_values_match_golden(self):
        for name, smiles in MOLECULES.items():
            actual = compute_2d(smiles)
            expected = self.golden["2d"][name]
            self.assertEqual(set(expected), set(actual), name)
            for family, values in actual.items():
                _compare_block(self, expected[family], values, "%s/%s" % (name, family))

    def test_3d_values_match_golden(self):
        for name in MOLECULES_3D:
            actual = compute_3d(MOLECULES[name])
            expected = self.golden["3d"][name]
            self.assertEqual(set(expected), set(actual), name)
            for family, values in actual.items():
                _compare_block(self, expected[family], values, "%s/%s" % (name, family))


if __name__ == "__main__":
    import sys

    if "--write-golden" in sys.argv:
        GOLDEN_PATH.parent.mkdir(parents=True, exist_ok=True)
        with GOLDEN_PATH.open("w") as handle:
            json.dump(snapshot(), handle, indent=1, sort_keys=True)
            handle.write("\n")
        print("wrote", GOLDEN_PATH)
    else:
        unittest.main()
