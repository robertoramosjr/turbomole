#!/usr/bin/env python3
"""Create the T3 production directories: M06-2X-D3(zero)/def2-TZVP, COSMO-GCM water (eps 80.4).

Start geometry = the T1 r2SCAN-3c minimum. Planar NH2 groups (angle sum
>= 359.5 deg) are pyramidalized, because a planar start keeps the optimizer
on the inversion saddle point at hybrid-functional level (LH- showed a real
imaginary mode of about -230 cm-1, 2026-12-15).

Usage:
    python3 prepare_t3.py [--only a,b] [--suffix _smoke] [--dir-name opt-...]
Reads species.csv and reactions.csv from the folder where the script is invoked
(project _insumos), writes <species>/<dir-name><suffix>/ and joblist_t3<suffix>.txt:
closed-shell species get "opt-freq"; open-shell ones get "opt" only (the
stability/broken-symmetry gate must run before any frequency).
"""
import argparse
import csv
import itertools
import math
import os
import re
import subprocess
import sys

BOHR = 0.529177210903
SETUP = os.path.expanduser("~/work_turbomole/scripts/setup_reaction_template.py")
RADII = {"h": 0.31, "c": 0.76, "n": 0.71, "o": 0.66}
FLAGS = ["--functional", "m06-2x", "--basis", "def2-TZVP", "--ri", "rijk",
         "--disp", "d3zero", "--grid", "4", "--cosmo", "--scfconv", "8",
         "--ricore", "2500", "--epsilon", "80.4"]


def read_coord(path):
    """Return [(symbol, x, y, z)] in Angstrom from a Turbomole coord file."""
    with open(path) as handle:
        body = handle.read().split("$coord")[1].split("\n$")[0]
    atoms = []
    for line in body.strip().splitlines():
        if "natoms=" in line:          # "$coord natoms= N" header written by define
            continue
        x, y, z, el = line.split()[:4]
        atoms.append((el.lower(), float(x) * BOHR, float(y) * BOHR, float(z) * BOHR))
    return atoms


def _sub(a, b):
    return [a[i] - b[i] for i in range(3)]


def _norm(v):
    return math.sqrt(sum(c * c for c in v))


def _angle(u, v):
    cos = sum(u[i] * v[i] for i in range(3)) / (_norm(u) * _norm(v))
    return math.degrees(math.acos(max(-1.0, min(1.0, cos))))


def neighbours(atoms, i):
    return [j for j, b in enumerate(atoms) if j != i and _norm(_sub(atoms[i][1:], b[1:]))
            < RADII[atoms[i][0]] + RADII[b[0]] + 0.4]


def pyramidalize_nh2(atoms, shift=0.25, tol=359.5):
    """Move the two H of every planar NH2 out of its plane; returns (atoms, n_changed)."""
    atoms = [list(a) for a in atoms]
    changed = 0
    for i, atom in enumerate(atoms):
        if atom[0] != "n":
            continue
        nb = neighbours(atoms, i)
        hs = [j for j in nb if atoms[j][0] == "h"]
        if len(nb) != 3 or len(hs) != 2:
            continue
        vecs = [_sub(atoms[j][1:], atom[1:]) for j in nb]
        if sum(_angle(u, v) for u, v in itertools.combinations(vecs, 2)) < tol:
            continue
        u, v = _sub(atoms[hs[0]][1:], atom[1:]), _sub(atoms[hs[1]][1:], atom[1:])
        normal = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
        length = _norm(normal)
        normal = [c / length for c in normal]
        for j in hs:
            for k in range(3):
                atoms[j][1 + k] += shift * normal[k]
        changed += 1
    return [tuple(a) for a in atoms], changed


def write_xyz(atoms, path, comment):
    with open(path, "w") as handle:
        handle.write(f"{len(atoms)}\n{comment}\n")
        for el, x, y, z in atoms:
            handle.write(f"{el.upper():2s} {x:14.8f} {y:14.8f} {z:14.8f}\n")


def species_in_reactions(path):
    used = set()
    with open(path) as handle:
        for row in csv.DictReader(handle):
            for side in ("reactants", "products"):
                for term in row[side].split("+"):
                    used.add(re.sub(r"^\d+\*", "", term.strip()))
    return used


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--only")
    parser.add_argument("--suffix", default="")
    parser.add_argument("--dir-name", default="opt-cosmo_def2-TZVP_m06-2x")
    args = parser.parse_args()
    here = os.path.dirname(os.path.abspath(sys.argv[0]))
    root = os.path.dirname(here)
    with open(os.path.join(here, "species.csv")) as handle:
        table = {r["name"]: r for r in csv.DictReader(handle)}
    wanted = set(args.only.split(",")) if args.only else species_in_reactions(
        os.path.join(here, "reactions.csv"))
    missing = wanted - set(table)
    if missing:
        sys.exit(f"unknown species: {sorted(missing)}")
    jobs = []
    for name in sorted(wanted):
        row = table[name]
        start = os.path.join(root, row["dir"], "coord")
        atoms, changed = pyramidalize_nh2(read_coord(start))
        out = os.path.join(root, name, args.dir_name + args.suffix)
        if not os.path.exists(out):
            os.makedirs(out + "_tmp")
            xyz = os.path.join(out + "_tmp", "start.xyz")
            write_xyz(atoms, xyz, f"{name} T1 geometry, {changed} NH2 pyramidalized")
            subprocess.run([sys.executable, SETUP, "--xyz", xyz, "--charge", row["charge"],
                            *FLAGS, "--output-dir", out], check=True)
            os.replace(xyz, os.path.join(out, "start.xyz"))
            os.rmdir(out + "_tmp")
        mode = "opt-freq" if row["mult"] == "1" else "opt"
        jobs.append(f"{out} {mode}")
        print(f"{name}: charge {row['charge']} mult {row['mult']} NH2 pyramidalized {changed} -> {mode}")
    with open(os.path.join(here, f"joblist_t3{args.suffix}.txt"), "w") as handle:
        handle.write("\n".join(jobs) + "\n")


if __name__ == "__main__":
    main()
