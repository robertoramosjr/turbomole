"""Rotational symmetry number (order of the proper rotation group) from a TURBOMOLE
`coord` file (bohr) or an xyz file. Brute force: candidate axes from atoms, atom-pair
midpoints and cross products; a rotation counts if it maps the atom set onto itself
(same element, within TOL angstrom). Linear molecules: 2 if centrosymmetric, else 1.
Usage: python3 symmetry_number.py <coord|xyz> [...]"""
import itertools
import sys

import numpy as np

BOHR = 0.529177210903
TOL = 0.1  # angstrom; opt geometries are symmetric to ~1e-3, COSMO noise <0.02


def read_geometry(path):
    els, xyz = [], []
    with open(path) as f:
        lines = f.read().splitlines()
    if lines and lines[0].strip().startswith("$coord"):
        for l in lines[1:]:
            if l.startswith("$"):
                break
            p = l.split()
            if len(p) >= 4:
                xyz.append([float(v) * BOHR for v in p[:3]]); els.append(p[3].lower())
    else:
        for l in lines[2:]:
            p = l.split()
            if len(p) >= 4:
                els.append(p[0].lower()); xyz.append([float(v) for v in p[1:4]])
    return els, np.array(xyz)


def _perm(R, els, X, tol=TOL):
    """Atom permutation induced by R (None if R does not map the molecule onto itself)."""
    Y = X @ R.T
    perm = []
    for i, e in enumerate(els):
        d = np.linalg.norm(X - Y[i], axis=1)
        d[[k for k, ek in enumerate(els) if ek != e]] = 9e9
        perm.append(int(d.argmin()))
        if d.min() > tol:
            return None
    return tuple(perm) if len(set(perm)) == len(perm) else None


def _maps(R, els, X, tol=TOL):
    return _perm(R, els, X, tol) is not None


def _rot(axis, ang):
    a = axis / np.linalg.norm(axis); c, s = np.cos(ang), np.sin(ang)
    K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + s * K + (1 - c) * K @ K


def symmetry_number(els, X, tol=TOL):
    els = list(els)
    if len(els) == 1:
        return 1
    m = np.array([{"h": 1.008, "c": 12.011, "n": 14.007, "o": 15.999}.get(e, 20.0) for e in els])
    X = X - (m[:, None] * X).sum(0) / m.sum()
    # linear
    ax = np.linalg.svd(X, full_matrices=False)[2][0]
    if np.linalg.norm(X - np.outer(X @ ax, ax), axis=1).max() < tol:
        return 2 if _maps(-np.eye(3), els, X, tol) else 1
    axes = []
    for v in X:
        if np.linalg.norm(v) > 1e-3: axes.append(v)
    for a, b in itertools.combinations(range(len(X)), 2):
        mid = X[a] + X[b]
        if np.linalg.norm(mid) > 1e-3: axes.append(mid)
        cr = np.cross(X[a], X[b])
        if np.linalg.norm(cr) > 1e-3: axes.append(cr)
        df = X[a] - X[b]
        if np.linalg.norm(df) > 1e-3: axes.append(df)
    Is = np.einsum("i,ij,ik->jk", m, X, X)  # inertia-like tensor eigvecs as extra axes
    axes += list(np.linalg.eigh(Is)[1].T)
    found = {tuple(range(len(els)))}  # operations identified by the atom permutation they induce
    for ax in axes:
        for n in range(2, 9):
            for k in range(1, n):
                R = _rot(ax, 2 * np.pi * k / n)
                p = _perm(R, els, X, tol)
                if p is not None:
                    found.add(p)
    return len(found)


if __name__ == "__main__":
    for p in sys.argv[1:]:
        print(p, symmetry_number(*read_geometry(p)))
