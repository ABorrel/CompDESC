from rdkit.Chem import AllChem
from rdkit.Chem.Fingerprints import FingerprintMols
from rdkit.Chem import MACCSkeys
from rdkit.Chem.AtomPairs import Pairs, Torsions
from rdkit import DataStructs


METRICS = {
    "Tanimoto": DataStructs.TanimotoSimilarity,
    "Dice": DataStructs.DiceSimilarity,
    "Cosine": DataStructs.CosineSimilarity,
    "Sokal": DataStructs.SokalSimilarity,
    "Russel": DataStructs.RusselSimilarity,
    "RogotGoldberg": DataStructs.RogotGoldbergSimilarity,
    "AllBit": DataStructs.AllBitSimilarity,
    "Kulczynski": DataStructs.KulczynskiSimilarity,
    "McConnaughey": DataStructs.McConnaugheySimilarity,
    "Asymmetric": DataStructs.AsymmetricSimilarity,
    "BraunBlanquet": DataStructs.BraunBlanquetSimilarity,
}


def compute_fingerprints(mol, type_fp):
    fingerprints = {}
    if type_fp == "Mol" or type_fp == "All":
        fingerprints["Mol"] = FingerprintMols.FingerprintMol(mol)
    if type_fp == "MACCS" or type_fp == "All":
        fingerprints["MACCS"] = MACCSkeys.GenMACCSKeys(mol)
    if type_fp == "pairs" or type_fp == "All":
        fingerprints["pairs"] = Pairs.GetAtomPairFingerprint(mol)
    if type_fp == "Torsion" or type_fp == "All":
        fingerprints["Torsion"] = Torsions.GetTopologicalTorsionFingerprint(mol)
    if type_fp == "Morgan" or type_fp == "All":
        fingerprints["Morgan"] = AllChem.GetMorganFingerprint(mol, 2)
    return fingerprints


def similarity(left, right, type_metric):
    metric = METRICS.get(type_metric)
    if metric is None:
        return None
    return metric(left, right)
