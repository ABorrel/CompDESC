from rdkit import Chem
from .AtomProperty import GetRelativeAtomicProperty

import numpy


################################################################

def _property_vector(mol, propertylabel):
    return [GetRelativeAtomicProperty(atom.GetSymbol(), propertylabel) for atom in mol.GetAtoms()]


def _moran_lags(mol, propertylabel, prefix, distance=None):
    n_atom = mol.GetNumAtoms()
    prolist = _property_vector(mol, propertylabel)
    aveweight = sum(prolist) / n_atom
    tempp = [numpy.square(x - aveweight) for x in prolist]
    weight_sum = sum(tempp)
    if distance is None:
        distance = Chem.GetDistanceMatrix(mol)
    accumulated = [0.0] * 9
    pair_count = [0] * 9
    centered = [value - aveweight for value in prolist]
    for i in range(n_atom):
        ci = centered[i]
        for j in range(n_atom):
            lag = distance[i, j]
            ilag = int(lag)
            if 1 <= ilag <= 8 and lag == ilag:
                accumulated[ilag] = accumulated[ilag] + ci * centered[j]
                pair_count[ilag] = pair_count[ilag] + 1
    result = {}
    for lag in range(1, 9):
        if weight_sum == 0 or pair_count[lag] == 0:
            value = 0.0
        else:
            value = (accumulated[lag] / pair_count[lag]) / (weight_sum / n_atom)
        result[prefix + str(lag)] = round(value, 6)
    return result


def getMoranAutocorrelation(mol,lag=1,propertylabel='m'):
    """
    #################################################################
    Calculation of Moran autocorrelation descriptors based on
    different property weights.
    #################################################################
    """
    return _moran_lags(mol, propertylabel, "lag")["lag" + str(lag)]

#############################

def getMATSm(mol):
    return _moran_lags(mol, 'm', 'MATSm')

def getMATSv(mol):
    return _moran_lags(mol, 'V', 'MATSv')

def getMATSe(mol):
    return _moran_lags(mol, 'En', 'MATSe')

def getMATSp(mol):
    return _moran_lags(mol, 'alapha', 'MATSp')


_moran = {"MATSm1":getMATSm,
          "MATSm2":getMATSm,
          "MATSm3":getMATSm,
          "MATSm4":getMATSm,
          "MATSm5":getMATSm,
          "MATSm6":getMATSm,
          "MATSm7":getMATSm,
          "MATSm8":getMATSm,
          "MATSv1":getMATSv,
          "MATSv2":getMATSv,
          "MATSv3":getMATSv,
          "MATSv4":getMATSv,
          "MATSv5":getMATSv,
          "MATSv6":getMATSv,
          "MATSv7":getMATSv,
          "MATSv8":getMATSv,
          "MATSe1":getMATSe,
          "MATSe2":getMATSe,
          "MATSe3":getMATSe,
          "MATSe4":getMATSe,
          "MATSe5":getMATSe,
          "MATSe6":getMATSe,
          "MATSe7":getMATSe,
          "MATSe8":getMATSe,
          "MATSp1":getMATSp,
          "MATSp2":getMATSp,
          "MATSp3":getMATSp,
          "MATSp4":getMATSp,
          "MATSp5":getMATSp,
          "MATSp6":getMATSp,
          "MATSp7":getMATSp,
          "MATSp8":getMATSp}


def GetMATS(mol):
    distance = Chem.GetDistanceMatrix(mol)
    dres={}
    dres.update(_moran_lags(mol, 'm', 'MATSm', distance))
    dres.update(_moran_lags(mol, 'V', 'MATSv', distance))
    dres.update(_moran_lags(mol, 'En', 'MATSe', distance))
    dres.update(_moran_lags(mol, 'alapha', 'MATSp', distance))
    return dres
