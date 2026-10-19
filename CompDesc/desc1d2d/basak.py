from collections import Counter

from rdkit import Chem
import numpy


def getEntropy(Probability):
    """
    #################################################################
    Calculation of entropy (Information content) for probability given
    #################################################################
    """
    res = 0.0
    for i in Probability:
        if i != 0:
            res = res - i * numpy.log2(i)

    return res


def _path_signatures(atomic_nums, paths):
    """Sorted atomic-number signatures used by Basak IC of order >= 1."""
    starts = {}
    ends = {}
    for index in paths:
        starts.setdefault(index[0], []).append(index)
        ends.setdefault(index[-1], []).append(index)

    signatures = []
    for i in range(len(atomic_nums)):
        temp = [atomic_nums[i]]
        for index in starts.get(i, ()):
            temp.extend(atomic_nums[kk] for kk in index[1:])
        for index in ends.get(i, ()):
            reversed_index = list(index)
            reversed_index.reverse()
            temp.extend(atomic_nums[kk] for kk in reversed_index[1:])
        temp.sort()
        signatures.append(tuple(temp))
    return signatures


def _ic_from_counts(counts):
    if not counts:
        return 0.0
    return getEntropy(numpy.array(list(counts), float) / sum(counts))


def getICn(mol, NumPath=1):
    """
    #################################################################
    Obtain the information content with order n proposed by Basak
    #################################################################
    """
    Hmol = Chem.AddHs(mol)
    atomic_nums = [atom.GetAtomicNum() for atom in Hmol.GetAtoms()]
    paths = Chem.FindAllPathsOfLengthN(Hmol, NumPath, useBonds=0, useHs=1)
    if len(paths) == 0:
        return 0.0
    return _ic_from_counts(Counter(_path_signatures(atomic_nums, paths)).values())


def getSICn(mol, n):
    """
    #################################################################
    Obtain the structural information content with order n
    proposed by Basak.
    #################################################################
    """
    Hmol = Chem.AddHs(mol)
    nAtoms = Hmol.GetNumAtoms()
    IC = getICn(mol, n)
    if nAtoms <= 1:
        BasakSIC = 0.0
    else:
        BasakSIC = IC / numpy.log2(nAtoms)
    return BasakSIC


def getCICn(mol, n):
    """
    #################################################################
    Obtain the complementary information content with order 1 proposed
    by Basak.
    #################################################################
    """
    Hmol = Chem.AddHs(mol)
    nAtoms = Hmol.GetNumAtoms()
    IC = getICn(mol, n)
    if nAtoms <= 1:
        BasakCIC = 0.0
    else:
        BasakCIC = numpy.log2(nAtoms) - IC
    return BasakCIC

############################################################################

def getIC0(mol):
    """
    #################################################################
    Obtain the information content with order 0 proposed by Basak
    #################################################################
    """

    Hmol = Chem.AddHs(mol)
    nAtoms = Hmol.GetNumAtoms()
    IC=[]
    for i in range(nAtoms):
        at = Hmol.GetAtomWithIdx(i)
        IC.append(at.GetAtomicNum())
    Unique=numpy.unique(IC)
    NAtomType=len(Unique)
    NTAtomType=numpy.zeros(NAtomType,float)
    for i in range(NAtomType):
        NTAtomType[i]=IC.count(Unique[i])

    if nAtoms != 0:
        #print sum(NTAtomType/nAtoms)
        BasakIC=getEntropy(NTAtomType/nAtoms)
    else:
        BasakIC = 0.0
        
    return BasakIC
        

def getSIC0(mol):
    """
    #################################################################
    Obtain the structural information content with order 0 
    #################################################################
    """

    Hmol = Chem.AddHs(mol)
    nAtoms = Hmol.GetNumAtoms()
    IC = getIC0(mol)
    if nAtoms <= 1:
        BasakSIC = 0.0
    else:
        BasakSIC = IC/numpy.log2(nAtoms)
    return BasakSIC
    

def getCIC0(mol):
    """
    #################################################################
    Obtain the complementary information content with order 0 
    #################################################################
    """
    Hmol = Chem.AddHs(mol)
    nAtoms = Hmol.GetNumAtoms()
    IC = getIC0(mol)
    if nAtoms<=1:
        BasakCIC=0.0
    else:
        BasakCIC=numpy.log2(nAtoms)-IC
    return BasakCIC

def getIC1(mol):
    return getICn(mol, NumPath=2)

def getIC2(mol):
    return getICn(mol, NumPath=3)

def getIC3(mol):
    return getICn(mol, NumPath=4)

def getIC4(mol):
    return getICn(mol, NumPath=5)

def getIC5(mol):
    return getICn(mol, NumPath=6)

def getIC6(mol):
    return getICn(mol, NumPath=7)

def getSIC1(mol):
    return getSICn(mol, 2)

def getSIC2(mol):
    return getSICn(mol, 3)

def getSIC3(mol):
    return getSICn(mol, 4)

def getSIC4(mol):
    return getSICn(mol, 5)

def getSIC5(mol):
    return getSICn(mol, 6)

def getSIC6(mol):
    return getSICn(mol, 7)

def getCIC1(mol):
    return getCICn(mol, 2)

def getCIC2(mol):
    return getCICn(mol, 3)

def getCIC3(mol):
    return getCICn(mol, 4)

def getCIC4(mol):
    return getCICn(mol, 5)

def getCIC5(mol):
    return getCICn(mol, 6)

def getCIC6(mol):
    return getCICn(mol, 7)

_basak={'CIC0':getCIC0,
        'CIC1':getCIC1,
        'CIC2':getCIC2,
        'CIC3':getCIC3,
        'CIC4':getCIC4,
        'CIC5':getCIC5,
        'CIC6':getCIC6,
        'SIC0':getSIC0,
        'SIC1':getSIC1,
        'SIC2':getSIC2,
        'SIC3':getSIC3,
        'SIC4':getSIC4,
        'SIC5':getSIC5,
        'SIC6':getSIC6,
        'IC0':getIC0,
        'IC1':getIC1,
        'IC2':getIC2,
        'IC3':getIC3,
        'IC4':getIC4,
        'IC5':getIC5,
        'IC6':getIC6
    }

def _ic0_from_atomic_nums(atomic_nums):
    n_atoms = len(atomic_nums)
    if n_atoms == 0:
        return 0.0
    unique = numpy.unique(atomic_nums)
    counts = numpy.zeros(len(unique), float)
    for i in range(len(unique)):
        counts[i] = atomic_nums.count(unique[i])
    return getEntropy(counts / n_atoms)


def Getbasak(mol):
    """
    #################################################################
    Get the dictionary of basak descriptors for given moelcule mol
    #################################################################
    """
    Hmol = Chem.AddHs(mol)
    atomic_nums = [atom.GetAtomicNum() for atom in Hmol.GetAtoms()]
    n_atoms = len(atomic_nums)
    logn = numpy.log2(n_atoms) if n_atoms > 1 else None

    def structural(ic):
        if n_atoms <= 1:
            return 0.0, 0.0
        return ic / logn, logn - ic

    values = {}
    ic0 = _ic0_from_atomic_nums(atomic_nums)
    sic0, cic0 = structural(ic0)
    values["IC0"] = ic0
    values["SIC0"] = sic0
    values["CIC0"] = cic0
    for order, length in enumerate(range(2, 8), start=1):
        paths = Chem.FindAllPathsOfLengthN(Hmol, length, useBonds=0, useHs=1)
        if len(paths) == 0:
            ic = 0.0
        else:
            ic = _ic_from_counts(Counter(_path_signatures(atomic_nums, paths)).values())
        sic, cic = structural(ic)
        values["IC%d" % order] = ic
        values["SIC%d" % order] = sic
        values["CIC%d" % order] = cic

    dresult = {}
    for DesLabel in _basak.keys():
        dresult[DesLabel] = round(values[DesLabel], 6)
    return dresult



