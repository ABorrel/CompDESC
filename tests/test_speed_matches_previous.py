"""
The faster Basak, CPSA, and geometry paths must match the previous math.

Each reference below is the algorithm shipped before those rewrites: Basak
groups environments with a nested comparison and computes IC, SIC, and CIC
as three separate passes; CPSA walks sphere points in Python; each geometry
descriptor builds its own distance matrix.
"""

import math
import unittest

import numpy
import scipy.linalg
from rdkit import Chem
from rdkit.Chem import AllChem

from CompDesc.desc1d2d import basak
from CompDesc.desc3d import asa3D, cpsa3D, geo3D
from CompDesc.desc3d.Atom3DProperty import GetAtomClassList, get_atomicMass
from CompDesc.desc3d.vector3d import Vector3d, pos_distance, pos_distance_sq
from CompDesc.io import parseSDFfor3DdescComputation
from tests.test_descriptor_values import MOLECULES, MOLECULES_3D

SHARED_GEOMETRY = (
    "W3DH",
    "W3D",
    "Petitj3D",
    "GeDi",
    "grav",
    "Harary3D",
    "AGDD",
    "SEig",
    "SPAN",
    "ASPAN",
)


def _previous_icn(mol, num_path):
    """Basak IC before the signatures were counted in one pass."""
    explicit = Chem.AddHs(mol)
    paths = Chem.FindAllPathsOfLengthN(explicit, num_path, useBonds=0, useHs=1)
    if len(paths) == 0:
        return 0.0
    environments = []
    for i in range(explicit.GetNumAtoms()):
        atom = explicit.GetAtomWithIdx(i)
        temp = [atom.GetAtomicNum()]
        for index in paths:
            if i == index[0]:
                temp = temp + [explicit.GetAtomWithIdx(kk).GetAtomicNum() for kk in index[1:]]
            if i == index[-1]:
                reversed_index = list(index)
                reversed_index.reverse()
                temp = temp + [explicit.GetAtomWithIdx(kk).GetAtomicNum() for kk in reversed_index[1:]]
        temp.sort()
        environments.append(temp)
    remaining = list(range(len(environments)))
    sizes = []
    for i in list(remaining):
        if i not in remaining:
            continue
        group = [j for j in remaining if environments[j] == environments[i]]
        for index in group:
            remaining.remove(index)
        sizes.append(float(len(group)))
    return basak.getEntropy(numpy.array(sizes, float) / sum(sizes))


def _previous_basak(mol):
    """IC, SIC, and CIC each call the information content on their own."""
    explicit_count = Chem.AddHs(mol).GetNumAtoms()
    values = {
        "IC0": basak.getIC0(mol),
        "SIC0": basak.getSIC0(mol),
        "CIC0": basak.getCIC0(mol),
    }
    for order, length in enumerate(range(2, 8), start=1):
        ic = _previous_icn(mol, length)
        sic_source = _previous_icn(mol, length)
        cic_source = _previous_icn(mol, length)
        if explicit_count <= 1:
            sic = 0.0
            cic = 0.0
        else:
            sic = sic_source / numpy.log2(explicit_count)
            cic = numpy.log2(explicit_count) - cic_source
        values["IC%d" % order] = ic
        values["SIC%d" % order] = sic
        values["CIC%d" % order] = cic
    return {key: round(values[key], 6) for key in basak._basak}


def _previous_neighbors(atoms, probe, index):
    atom = atoms[index]
    limit = atom.radius + probe + probe
    neighbors = []
    for other in range(len(atoms)):
        if other == index:
            continue
        if pos_distance(atom.pos, atoms[other].pos) < limit + atoms[other].radius:
            neighbors.append(other)
    return neighbors


def _previous_asa(atoms, probe, n_sphere_point):
    """Python sphere walk from before calculate_asa moved to NumPy."""
    sphere_points = asa3D.generate_sphere_points(n_sphere_point)
    const = 4.0 * math.pi / len(sphere_points)
    test_point = Vector3d()
    areas = []
    for index, atom in enumerate(atoms):
        neighbors = _previous_neighbors(atoms, probe, index)
        closest = 0
        radius = probe + atom.radius
        accessible = 0
        for point in sphere_points:
            test_point.x = point[0] * radius + atom.pos.x
            test_point.y = point[1] * radius + atom.pos.y
            test_point.z = point[2] * radius + atom.pos.z
            order = list(range(closest, len(neighbors))) + list(range(closest))
            buried = False
            for cursor in order:
                other = atoms[neighbors[cursor]]
                limit = other.radius + probe
                if pos_distance_sq(other.pos, test_point) < limit * limit:
                    closest = cursor
                    buried = True
                    break
            if not buried:
                accessible += 1
        areas.append(const * accessible * radius * radius)
    return areas


def _previous_charge_sa(coords, probe, n_sphere_point):
    atoms = GetAtomClassList(coords)
    areas = _previous_asa(atoms, probe, n_sphere_point)
    return [[coords[i][3], coords[i][4], areas[i]] for i in range(len(areas))]


def _previous_cpsa(coords):
    charge = _previous_charge_sa(coords, 1.5, 5000)
    surface = _previous_charge_sa(coords, 0, 960)
    result = {}
    for label, function in cpsa3D._cpsa3D.items():
        if label == "MSA":
            value = sum(row[2] for row in surface)
        else:
            value = function(charge)
        if math.isnan(value):
            result[label] = "NA"
        else:
            result[label] = round(value, 6)
    return result


def _xyz(coords, heavy_only):
    points = []
    for atom in coords:
        if heavy_only and atom[3] == "H":
            continue
        points.append([float(atom[0]), float(atom[1]), float(atom[2])])
    return points


def _previous_geometry(coords):
    """Each descriptor builds the distance matrix the way it did on its own."""
    all_xyz = _xyz(coords, heavy_only=False)
    heavy_xyz = _xyz(coords, heavy_only=True)
    dist_all = geo3D.GetGementricalDistanceMatrix(all_xyz)
    dist_heavy = geo3D.GetGementricalDistanceMatrix(heavy_xyz)
    eccentricity = numpy.amax(dist_all, axis=0)

    grav = 0.0
    for i in range(len(coords) - 1):
        for j in range(i + 1, len(coords)):
            distance = geo3D.GetAtomDistance(
                [coords[i][0], coords[i][1], coords[i][2]],
                [coords[j][0], coords[j][1], coords[j][2]],
            )
            if numpy.power(distance, 2) != 0.0:
                grav += get_atomicMass(coords[i][3]) * get_atomicMass(coords[j][3]) / numpy.power(distance, 2)

    harary = 0.0
    n_atom = len(all_xyz)
    for i in range(n_atom - 1):
        for j in range(i + 1, n_atom):
            if dist_all[i, j] != 0:
                harary += 1.0 / dist_all[i, j]

    _u, singular, _vt = scipy.linalg.svd(dist_all)
    masses = [[get_atomicMass(atom[3]), [atom[0], atom[1], atom[2]]] for atom in coords]
    center = geo3D._GetMassCenter(masses)
    span = float(max(geo3D.GetAtomDistance(row[1], center) for row in masses))
    return {
        "W3DH": numpy.sum(dist_all) / 2.0,
        "W3D": numpy.sum(dist_heavy) / 2.0,
        "Petitj3D": max(eccentricity) / min(eccentricity) - 1.0,
        "GeDi": max(eccentricity),
        "grav": float(grav) / 100.0,
        "Harary3D": harary,
        "AGDD": sum(sum(dist_all)) / n_atom,
        "SEig": sum(abs(singular)),
        "SPAN": span,
        "ASPAN": math.pow(span / n_atom, 0.5),
    }


def _embed(smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if AllChem.EmbedMolecule(mol, randomSeed=0xF00D) != 0 or mol.GetNumConformers() < 1:
        raise RuntimeError("3D embedding failed for %s" % smiles)
    return mol, parseSDFfor3DdescComputation(Chem.MolToMolBlock(mol))


class TestSpeedMatchesPrevious(unittest.TestCase):
    def test_basak_matches_three_separate_passes(self):
        for name, smiles in MOLECULES.items():
            mol = Chem.MolFromSmiles(smiles)
            actual = basak.Getbasak(mol)
            expected = _previous_basak(mol)
            self.assertEqual(set(actual), set(expected), name)
            for key in expected:
                self.assertEqual(actual[key], expected[key], "%s[%s]" % (name, key))

    def test_cpsa_matches_the_python_sphere_walk(self):
        for name in MOLECULES_3D:
            _mol, coords = _embed(MOLECULES[name])
            atoms = GetAtomClassList(coords)
            for probe, points in ((1.5, 5000), (0, 960)):
                actual = asa3D.calculate_asa(atoms, probe, points)
                expected = _previous_asa(atoms, probe, points)
                self.assertEqual(len(actual), len(expected), name)
                for index, (got, want) in enumerate(zip(actual, expected)):
                    self.assertEqual(got, want, "%s probe %s atom %s" % (name, probe, index))
            actual = cpsa3D.GetCPSA3D(coords)
            expected = _previous_cpsa(coords)
            self.assertEqual(set(actual), set(expected), name)
            for key in expected:
                self.assertEqual(actual[key], expected[key], "%s[%s]" % (name, key))

    def test_shared_geometry_matches_separate_matrices(self):
        for name in MOLECULES_3D:
            mol, coords = _embed(MOLECULES[name])
            actual = geo3D.GetGeo3D(coords, mol)
            expected = _previous_geometry(coords)
            for key in SHARED_GEOMETRY:
                self.assertEqual(actual[key], round(expected[key], 6), "%s[%s]" % (name, key))
