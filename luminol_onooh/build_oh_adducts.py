#!/usr/bin/env python3
"""Build the .OH ring adducts of luminol (C5-C8 of LH2 and LH-) and check them.

Start geometry = the M06-2X/COSMO minimum of the parent. The attacked carbon is
made sp3: OH on one face (C-O 1.43 A), its H (or NH2 at C5) tilted to the other.
Level flags are imported from prepare_t3.py so the adducts match T3 exactly.

Usage (on harpia, from the project _insumos folder or with --root):
    python3 build_oh_adducts.py build --root ~/work_turbomole/luminol_onooh
    python3 build_oh_adducts.py check <calc_dir> <carbon_index_0based>
"""
import argparse
import math
import os
import subprocess
import sys

from prepare_t3 import BOHR, FLAGS, SETUP, neighbours, read_coord, write_xyz

PROD = "opt-cosmo_def2-TZVP_m06-2x"
PARENTS = {"lh2oh": ("lh2_n2n3", 0), "lhoh": ("lh-_n3", -1)}
# 0-based index in the parent coord file (atom 9 carries the NH2 = C5)
SITES = {"c5": 9, "c6": 8, "c7": 7, "c8": 6}
TILT = math.radians(54.7)
CO, OH, MAX_CO = 1.43, 0.97, 1.55


def _add(a, b, s=1.0):
    return [a[i] + s * b[i] for i in range(3)]


def _unit(v):
    n = math.sqrt(sum(c * c for c in v))
    return [c / n for c in v]


def _cross(u, v):
    return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]


def _dot(u, v):
    return sum(u[i] * v[i] for i in range(3))


def _rotate(v, axis, angle):
    c, s = math.cos(angle), math.sin(angle)
    cr, d = _cross(axis, v), _dot(axis, v)
    return [v[i] * c + cr[i] * s + axis[i] * d * (1 - c) for i in range(3)]


def species_name(prefix, site):
    return f"{prefix}_{site}_rad" + ("-" if PARENTS[prefix][1] else "")


def add_oh(atoms, ic):
    """Return atoms of the adduct: parent order, then O and H appended."""
    pos = [list(a[1:]) for a in atoms]
    nb = neighbours(atoms, ic)
    ring = [j for j in nb if atoms[j][0] == "c"]
    subs = [j for j in nb if j not in ring]
    if atoms[ic][0] != "c" or len(ring) != 2 or len(subs) != 1:
        raise ValueError(f"atom {ic} is not a substituted aromatic carbon")
    sub, c = subs[0], pos[ic]
    a, b = (_unit(_add(pos[j], c, -1)) for j in ring)
    out = _unit([-(a[i] + b[i]) for i in range(3)])      # outward, in plane
    normal = _unit(_cross(a, b))
    axis = _unit(_cross(out, normal))                     # ring tangent
    d_sub = _add([x * math.cos(TILT) for x in out], normal, -math.sin(TILT))
    d_oh = _add([x * math.cos(TILT) for x in out], normal, math.sin(TILT))
    # rotate the substituent (with its own H, if NH2) from "out" towards -normal
    angle = TILT if _dot(_rotate(out, axis, TILT), d_sub) > 0.99 else -TILT
    group = [sub] + [j for j in neighbours(atoms, sub) if j != ic]
    for j in group:
        pos[j] = _add(c, _rotate(_add(pos[j], c, -1), axis, angle))
    o = _add(c, d_oh, CO)
    h_dir = _add([x * math.cos(math.radians(72)) for x in d_oh], axis,
                 math.sin(math.radians(72)))
    h = _add(o, h_dir, OH)
    new = [(atoms[i][0], *pos[i]) for i in range(len(atoms))]
    return new + [("o", *o), ("h", *h)]


def co_distance(coord_path, ic):
    """Distance (A) between carbon ic and the adduct O (second-to-last atom)."""
    atoms = read_coord(coord_path)
    return math.dist(atoms[ic][1:], atoms[-2][1:])


def build(root):
    for prefix, (parent, charge) in PARENTS.items():
        atoms = read_coord(os.path.join(root, parent, PROD, "coord"))
        for site, ic in SITES.items():
            name = species_name(prefix, site)
            out = os.path.join(root, name, PROD)
            if os.path.exists(out):
                print(f"{name}: exists, skipped")
                continue
            os.makedirs(out + "_tmp")
            xyz = os.path.join(out + "_tmp", "start.xyz")
            write_xyz(add_oh(atoms, ic), xyz, f"{name}: OH at {site} of {parent}")
            subprocess.run([sys.executable, SETUP, "--xyz", xyz, "--charge", str(charge),
                            *FLAGS, "--output-dir", out], check=True)
            os.replace(xyz, os.path.join(out, "start.xyz"))
            os.rmdir(out + "_tmp")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--root", required=True)
    c = sub.add_parser("check")
    c.add_argument("calc_dir")
    c.add_argument("carbon", type=int)
    args = parser.parse_args()
    if args.cmd == "build":
        build(os.path.expanduser(args.root))
        return
    d = co_distance(os.path.join(args.calc_dir, "coord"), args.carbon)
    print(f"C-O = {d:.3f} A")
    sys.exit(0 if d <= MAX_CO else 1)


if __name__ == "__main__":
    main()
