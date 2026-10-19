"""
Routines to calculate the Accessible Surface Area of a set of atoms.
The algorithm is adapted from the Rose lab's chasa.py, which uses
the dot density technique found in:

Shrake, A., and J. A. Rupley. "Environment and Exposure to Solvent
of Protein Atoms. Lysozyme and Insulin." JMB (1973) 79:351-371.
"""


import math
import numpy
from .vector3d import pos_distance


def generate_sphere_points(n):
    """
    Returns list of 3d coordinates of points on a sphere using the
    Golden Section Spiral algorithm.
    """
    points = []
    inc = math.pi * (3 - math.sqrt(5))
    offset = 2 / float(n)
    for k in range(int(n)):
        y = k * offset - 1 + (offset / 2)
        r = math.sqrt(1 - y*y)
        phi = k * inc
        points.append([math.cos(phi)*r, y, math.sin(phi)*r])
    return points


def find_neighbor_indices(atoms, probe, k):
    """
    Returns list of indices of atoms within probe distance to atom k. 
    """
    neighbor_indices = []
    atom_k = atoms[k]
    radius = atom_k.radius + probe + probe
    indices = list(range(k))
    indices = indices + list(range(k+1, len(atoms)))
    for i in indices:
        atom_i = atoms[i]
        dist = pos_distance(atom_k.pos, atom_i.pos)
        if dist < radius + atom_i.radius:
            neighbor_indices.append(i)
    return neighbor_indices


def calculate_asa(atoms, probe, n_sphere_point=960):
    """
    Returns list of accessible surface areas of the atoms, using the probe
    and atom radius to define the surface.

    A sphere point is buried when its squared distance to any neighbor is
    strictly below (neighbor radius + probe)^2. Neighbor order does not
    change that count.
    """
    sphere_points = numpy.asarray(generate_sphere_points(n_sphere_point), dtype=float)
    n_points = len(sphere_points)
    const = 4.0 * math.pi / n_points
    positions = numpy.array([[atom.pos.x, atom.pos.y, atom.pos.z] for atom in atoms], dtype=float)
    radii = numpy.array([atom.radius for atom in atoms], dtype=float)
    areas = []
    for i, atom_i in enumerate(atoms):
        neighbor_indices = find_neighbor_indices(atoms, probe, i)
        radius = probe + atom_i.radius
        if not neighbor_indices:
            n_accessible_point = n_points
        else:
            neighbors = numpy.asarray(neighbor_indices, dtype=int)
            test_points = sphere_points * radius + positions[i]
            delta = test_points[:, None, :] - positions[neighbors][None, :, :]
            diff_sq = delta[:, :, 0] * delta[:, :, 0] + delta[:, :, 1] * delta[:, :, 1] + delta[:, :, 2] * delta[:, :, 2]
            neighbor_radius = radii[neighbors] + probe
            buried = numpy.any(diff_sq < neighbor_radius * neighbor_radius, axis=1)
            n_accessible_point = int(n_points - int(buried.sum()))
        area = const * n_accessible_point * radius * radius
        areas.append(area)
    return areas
