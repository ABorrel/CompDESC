from re import search

KNIME_NAMES = [
    "SlogP", "SMR", "LabuteASA", "TPSA", "AMW", "ExactMW", "NumLipinskiHBA",
    "NumLipinskiHBD", "NumRotatableBonds", "NumHBD", "NumHBA", "NumAmideBonds",
    "NumHeteroAtoms", "NumHeavyAtoms", "NumAtoms", "NumStereocenters",
    "NumUnspecifiedStereocenters", "NumRings", "NumAromaticRings",
    "NumSaturatedRings", "NumAliphaticRings", "NumAromaticHeterocycles",
    "NumSaturatedHeterocycles", "NumAliphaticHeterocycles", "NumAromaticCarbocycles",
    "NumSaturatedCarbocycles", "NumAliphaticCarbocycles", "FractionCSP3", "Chi0v",
    "Chi1v", "Chi2v", "Chi3v", "Chi4v", "Chi1n", "Chi2n", "Chi3n", "Chi4n",
    "HallKierAlpha", "kappa1", "kappa2", "kappa3", "slogp_VSA1", "slogp_VSA2",
    "slogp_VSA3", "slogp_VSA4", "slogp_VSA5", "slogp_VSA6", "slogp_VSA7",
    "slogp_VSA8", "slogp_VSA9", "slogp_VSA10", "slogp_VSA11", "slogp_VSA12",
    "smr_VSA1", "smr_VSA2", "smr_VSA3", "smr_VSA4", "smr_VSA5", "smr_VSA6",
    "smr_VSA7", "smr_VSA8", "smr_VSA9", "smr_VSA10", "peoe_VSA1", "peoe_VSA2",
    "peoe_VSA3", "peoe_VSA4", "peoe_VSA5", "peoe_VSA6", "peoe_VSA7", "peoe_VSA8",
    "peoe_VSA9", "peoe_VSA10", "peoe_VSA11", "peoe_VSA12", "peoe_VSA13",
    "peoe_VSA14", "MQN1", "MQN2", "MQN3", "MQN4", "MQN5", "MQN6", "MQN7", "MQN8",
    "MQN9", "MQN10", "MQN11", "MQN12", "MQN13", "MQN14", "MQN15", "MQN16", "MQN17",
    "MQN18", "MQN19", "MQN20", "MQN21", "MQN22", "MQN23", "MQN24", "MQN25", "MQN26",
    "MQN27", "MQN28", "MQN29", "MQN30", "MQN31", "MQN32", "MQN33", "MQN34", "MQN35",
    "MQN36", "MQN37", "MQN38", "MQN39", "MQN40", "MQN41", "MQN42",
]


def to_knime(all2d):
    """Map a 2D descriptor dict onto the KNIME column names."""
    renamed = {}
    for desc in KNIME_NAMES:
        if search("peoe_", desc):
            renamed[desc] = all2d[desc.upper()]
        elif search("slogp_", desc):
            renamed[desc] = all2d["SlogP_" + desc.split("_")[-1]]
        elif search("smr_", desc):
            renamed[desc] = all2d[desc.upper()]
        elif search("kappa", desc):
            renamed[desc] = all2d["s%s" % (desc)]
        elif search("Chi.v", desc):
            renamed[desc] = all2d["Chi%s%s" % (desc[4], desc[3])]
        elif search("Chi.n", desc):
            renamed[desc] = all2d["Chiv%s" % (desc[3])]
        elif desc == "ExactMW":
            renamed[desc] = all2d["ExactMolWt"]
        elif desc == "NumAtoms":
            renamed[desc] = all2d["NumAllatoms"]
        elif desc == "NumHeteroAtoms":
            renamed[desc] = all2d["NumHeteroatoms"]
        elif desc == "NumHeavyAtoms":
            renamed[desc] = all2d["HeavyAtomCount"]
        elif desc == "NumRings":
            renamed[desc] = all2d["RingCount"]
        elif desc == "NumHBD":
            renamed[desc] = all2d["NumHDonors"]
        elif desc == "NumHBA":
            renamed[desc] = all2d["NumHAcceptors"]
        elif desc == "SlogP":
            renamed[desc] = all2d["MolLogP"]
        elif desc == "SMR":
            renamed[desc] = all2d["MolMR"]
        elif desc == "AMW":
            renamed[desc] = all2d["MolWt"]
        else:
            renamed[desc] = all2d[desc]
    return renamed
