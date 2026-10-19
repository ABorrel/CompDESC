from rdkit import Chem
from .AtomProperty import GetRelativeAtomicProperty

import numpy


def _property_vector(mol, propertylabel):
    return [GetRelativeAtomicProperty(atom.GetSymbol(), propertylabel) for atom in mol.GetAtoms()]


def _moreau_lags(mol, propertylabel, prefix, distance=None):
    """Moreau-Broto lags 1-8. Pair products are added in atom-index order."""
    n_atom = mol.GetNumAtoms()
    if distance is None:
        distance = Chem.GetDistanceMatrix(mol)
    props = _property_vector(mol, propertylabel)
    accumulated = [0.0] * 9
    for i in range(n_atom):
        pi = props[i]
        for j in range(n_atom):
            lag = distance[i, j]
            ilag = int(lag)
            if 1 <= ilag <= 8 and lag == ilag:
                accumulated[ilag] = accumulated[ilag] + pi * props[j]
    return {prefix + str(lag): round(numpy.log(accumulated[lag] / 2 + 1), 6) for lag in range(1, 9)}


def getMBautocorelation(mol, lag=1, propertylabel='m'):
    """
    #################################################################
    Calculation of Moreau-Broto autocorrelation descriptors based on 
    different properties (mass, volume, electro, polarizability).
    #################################################################
    """
    values = _moreau_lags(mol, propertylabel, "lag")
    return values["lag" + str(lag)]

###############

def getMBAm(mol):
    """
    #################################################################
    Calculation of Moreau-Broto autocorrelation descriptors based on 
    carbon-scaled atomic mass.
    #################################################################
    """
    return _moreau_lags(mol, 'm', 'MBAm')


def getMBAv(mol):
    """
    #################################################################
    Calculation of Moreau-Broto autocorrelation descriptors based on 
    carbon-scaled atomic van der Waals volume.
    #################################################################
    """
    return _moreau_lags(mol, 'V', 'MBAv')

def getMBAe(mol):
    """
    #################################################################
    Calculation of Moreau-Broto autocorrelation descriptors based on 
    carbon-scaled atomic Sanderson electronegativity.
    #################################################################
    """
    return _moreau_lags(mol, 'En', 'MBAe')

def getMBAp(mol):
    """
    #################################################################
    Calculation of Moreau-Broto autocorrelation descriptors based on 
    carbon-scaled atomic polarizability.
    #################################################################
    """
    return _moreau_lags(mol, 'alapha', 'MBAp')


_MBA = {"MBAm1":getMBAm,
        "MBAm2":getMBAm,
        "MBAm3":getMBAm,
        "MBAm4":getMBAm,
        "MBAm5":getMBAm,
        "MBAm6":getMBAm,
        "MBAm7":getMBAm,
        "MBAm8":getMBAm,
        "MBAv1":getMBAv,
        "MBAv2":getMBAv,
        "MBAv3":getMBAv,
        "MBAv4":getMBAv,
        "MBAv5":getMBAv,
        "MBAv6":getMBAv,
        "MBAv7":getMBAv,
        "MBAv8":getMBAv,
        "MBAe1":getMBAe,
        "MBAe2":getMBAe,
        "MBAe3":getMBAe,
        "MBAe4":getMBAe,
        "MBAe5":getMBAe,
        "MBAe6":getMBAe,
        "MBAe7":getMBAe,
        "MBAe8":getMBAe,
        "MBAp1":getMBAp,
        "MBAp2":getMBAp,
        "MBAp3":getMBAp,
        "MBAp4":getMBAp,
        "MBAp5":getMBAp,
        "MBAp6":getMBAp,
        "MBAp7":getMBAp,
        "MBAp8":getMBAp}


def GetMBA(mol):
    distance = Chem.GetDistanceMatrix(mol)
    dres={}
    dres.update(_moreau_lags(mol, 'm', 'MBAm', distance))
    dres.update(_moreau_lags(mol, 'V', 'MBAv', distance))
    dres.update(_moreau_lags(mol, 'En', 'MBAe', distance))
    dres.update(_moreau_lags(mol, 'alapha', 'MBAp', distance))
    return dres
