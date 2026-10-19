from rdkit import Chem
from .AtomProperty import GetRelativeAtomicProperty
import numpy

def _property_vector(mol, propertylabel):
    return [GetRelativeAtomicProperty(atom.GetSymbol(), propertylabel) for atom in mol.GetAtoms()]


def _geary_lags(mol, propertylabel, prefix, distance=None):
    n_atom = mol.GetNumAtoms()
    prolist = _property_vector(mol, propertylabel)
    aveweight = sum(prolist) / n_atom
    tempp = [numpy.square(x - aveweight) for x in prolist]
    weight_sum = sum(tempp)
    if distance is None:
        distance = Chem.GetDistanceMatrix(mol)
    accumulated = [0.0] * 9
    pair_count = [0] * 9
    for i in range(n_atom):
        pi = prolist[i]
        for j in range(n_atom):
            lag = distance[i, j]
            ilag = int(lag)
            if 1 <= ilag <= 8 and lag == ilag:
                accumulated[ilag] = accumulated[ilag] + numpy.square(pi - prolist[j])
                pair_count[ilag] = pair_count[ilag] + 1
    result = {}
    for lag in range(1, 9):
        if weight_sum == 0 or pair_count[lag] == 0:
            value = 0
        else:
            value = (accumulated[lag] / pair_count[lag] / 2) / (weight_sum / (n_atom - 1))
        result[prefix + str(lag)] = round(value, 6)
    return result


def getGearyAutocorrelation(mol, lag=1, propertylabel='m'):
    """
    #################################################################
    Calculation of Geary autocorrelation descriptors based on
    different property weights.
    #################################################################
    """
    return _geary_lags(mol, propertylabel, "lag")["lag" + str(lag)]


###########

def getGATSm(mol):
    return _geary_lags(mol, 'm', 'GATSm')

def getGATSv(mol):
    return _geary_lags(mol, 'V', 'GATSv')

def getGATSe(mol):
    return _geary_lags(mol, 'En', 'GATSe')

def getGATSp(mol):
    return _geary_lags(mol, 'alapha', 'GATSp')


_geary = {"GATSm1":getGATSm,
          "GATSm2":getGATSm,
          "GATSm3":getGATSm,
          "GATSm4":getGATSm,
          "GATSm5":getGATSm,
          "GATSm6":getGATSm,
          "GATSm7":getGATSm,
          "GATSm8":getGATSm,
          "GATSv1":getGATSv,
          "GATSv2":getGATSv,
          "GATSv3":getGATSv,
          "GATSv4":getGATSv,
          "GATSv5":getGATSv,
          "GATSv6":getGATSv,
          "GATSv7":getGATSv,
          "GATSv8":getGATSv,
          "GATSe1":getGATSe,
          "GATSe2":getGATSe,
          "GATSe3":getGATSe,
          "GATSe4":getGATSe,
          "GATSe5":getGATSe,
          "GATSe6":getGATSe,
          "GATSe7":getGATSe,
          "GATSe8":getGATSe,
          "GATSp1":getGATSp,
          "GATSp2":getGATSp,
          "GATSp3":getGATSp,
          "GATSp4":getGATSp,
          "GATSp5":getGATSp,
          "GATSp6":getGATSp,
          "GATSp7":getGATSp,
          "GATSp8":getGATSp}


def GetGATS(mol):
    distance = Chem.GetDistanceMatrix(mol)
    res={}
    res.update(_geary_lags(mol, 'm', 'GATSm', distance))
    res.update(_geary_lags(mol, 'V', 'GATSv', distance))
    res.update(_geary_lags(mol, 'En', 'GATSe', distance))
    res.update(_geary_lags(mol, 'alapha', 'GATSp', distance))
    return res
