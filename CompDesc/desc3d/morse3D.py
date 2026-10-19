from rdkit.Chem import rdMolDescriptors
import math

def calcMorseVector(mol3D):
    try:
        return list(rdMolDescriptors.CalcMORSE(mol3D))
    except Exception:
        return []


def getMORSE(mol3D, lmorse=None):
    dout = {}
    if lmorse is None:
        lmorse = calcMorseVector(mol3D)

    if lmorse != []:
        for i in range(1, len(lmorse) + 1):
            val = lmorse[i - 1]
            if math.isnan(val) == True:
                dout["MORSE" + str(i)] = "NA"
            else:
                dout["MORSE" + str(i)] = round(val, 6)

        return dout
    else:
        for desc in _morse3D.keys():
            dout[desc] = "NA"
        return dout


_morse3D = {}
ldesc = ["MORSE" + str(i) for i in range(1, 225)]
for desc in ldesc:
    _morse3D[desc] = getMORSE


def GetMorse3D(mol3D, lmorse=None):
    return getMORSE(mol3D, lmorse)
