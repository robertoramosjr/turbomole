#!/usr/bin/env python3
"""
Build the starting xyz geometries of the luminol + peroxynitrite study (T1).

Luminol family is generated from one planar frame (IUPAC numbering:
5-amino-2,3-dihydrophthalazine-1,4-dione), with the H atoms placed on
N2/N3/O1/O4 to enumerate tautomers. Small N/O species are built from
internal coordinates. Names encode the protonated sites (e.g. lh2_n2n3,
lh-_n2 = anion with the H on N2). Geometries are guesses only: they are
pre-optimized with xtb and then with DFT.

Usage:
    python build_species.py [--out xyz]
Writes <out>/<name>.xyz and species.csv next to this script.
"""

import argparse
import csv
import math
import os

FRAME = [
    ("C", 1.212, 1.400), ("N", 2.424, 0.700), ("N", 2.424, -0.700),
    ("C", 1.212, -1.400), ("C", 0.000, -0.700), ("C", 0.000, 0.700),
    ("C", -1.212, 1.400), ("C", -2.424, 0.700), ("C", -2.424, -0.700),
    ("C", -1.212, -1.400), ("O", 1.212, 2.630), ("O", 1.212, -2.630),
    ("H", -1.212, 2.490), ("H", -3.368, 1.245), ("H", -3.368, -1.245),
    ("N", -1.212, -2.780), ("H", -0.337, -3.285), ("H", -2.087, -3.285),
]
MOBILE_H = {
    "n2": (3.299, 1.205), "n3": (3.299, -1.205),
    "o1": (2.050, 3.110), "o4": (2.050, -3.110),
}


def luminol(sites):
    atoms = [(el, x, y, 0.0) for el, x, y in FRAME]
    return atoms + [("H", *MOBILE_H[s], 0.0) for s in sites]


def luminol_n2_hydroxy():
    """O-transfer candidate: N2-OH, H on N3 (C8H7N3O3)."""
    return luminol(["n3"]) + [("O", 3.60, 1.38, 0.0), ("H", 3.85, 1.50, 0.93)]


def luminol_c8_hydroxy():
    """O-transfer candidate: hydroxylation para to NH2 (C8), diketo form."""
    atoms = luminol(["n2", "n3"])
    del atoms[12]  # H on C8
    return atoms + [("O", -1.212, 2.760, 0.0), ("H", -0.300, 3.080, 0.0)]


def place(p1, p2, p3, r, ang, dih):
    """NeRF: atom bonded to p1 (angle with p2, dihedral with p3)."""
    def sub(a, b):
        return [a[i] - b[i] for i in range(3)]

    def unit(a):
        n = math.sqrt(sum(v * v for v in a))
        return [v / n for v in a]

    def cross(a, b):
        return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0]]

    ang, dih = math.radians(ang), math.radians(dih)
    bc = unit(sub(p1, p2))
    n = unit(cross(sub(p2, p3), bc))
    m = cross(n, bc)
    d = [-r * math.cos(ang), r * math.sin(ang) * math.cos(dih),
         r * math.sin(ang) * math.sin(dih)]
    return [p1[i] + d[0] * bc[i] + d[1] * m[i] + d[2] * n[i] for i in range(3)]


def onoo(dih_onoo, dih_hoon=None):
    """O1=N-O2-O3(-H). dih_onoo: O1-N-O2-O3 (0 cis, 180 trans)."""
    n = [0.0, 0.0, 0.0]
    o2 = [1.40, 0.0, 0.0]
    o1 = [1.19 * math.cos(math.radians(114)), 1.19 * math.sin(math.radians(114)), 0.0]
    o3 = place(o2, n, o1, 1.42, 110, dih_onoo)
    atoms = [("N", *n), ("O", *o1), ("O", *o2), ("O", *o3)]
    if dih_hoon is not None:
        atoms.append(("H", *place(o3, o2, n, 0.97, 102, dih_hoon)))
    return atoms


def trigonal(center, r, angles, z=0.0):
    return [(center, r * math.cos(math.radians(a)), r * math.sin(math.radians(a)), z)
            for a in angles]


def onooco2(dih_onoo):
    atoms = onoo(dih_onoo)
    n, o2, o3 = [list(a[1:]) for a in (atoms[0], atoms[2], atoms[3])]
    c = place(o3, o2, n, 1.45, 110, 100)
    oa = place(c, o3, o2, 1.23, 118, 0)
    ob = place(c, o3, o2, 1.23, 114, 180)
    return atoms + [("C", *c), ("O", *oa), ("O", *ob)]


def small_species():
    no3 = [("N", 0.0, 0.0, 0.0)] + trigonal("O", 1.26, (90, 210, 330))
    co3 = [("C", 0.0, 0.0, 0.0)] + trigonal("O", 1.29, (90, 210, 330))
    hco3 = [("C", 0.0, 0.0, 0.0), ("O", 0.0, 1.36, 0.0),
            *trigonal("O", 1.25, (210, 330)), ("H", 0.92, 1.66, 0.0)]
    return {
        "oh_rad": ([("O", 0, 0, 0), ("H", 0.97, 0, 0)], 0, 2),
        "h2o": ([("O", 0, 0, 0), ("H", 0.96, 0, 0), ("H", -0.24, 0.93, 0)], 0, 1),
        "no2_rad": ([("N", 0, 0, 0), ("O", 1.09, 0.48, 0), ("O", -1.09, 0.48, 0)], 0, 2),
        "no2-": ([("N", 0, 0, 0), ("O", 1.07, 0.66, 0), ("O", -1.07, 0.66, 0)], -1, 1),
        "hno2_trans": ([("N", 0, 0, 0), ("O", -0.55, 1.03, 0), ("O", 1.43, 0, 0),
                        ("H", 1.70, -0.93, 0)], 0, 1),
        "no3-": (no3, -1, 1),
        "co2": ([("C", 0, 0, 0), ("O", 1.16, 0, 0), ("O", -1.16, 0, 0)], 0, 1),
        "co3_rad-": (co3, -1, 2),
        "hco3-": (hco3, -1, 1),
        "onooh_cc": (onoo(0, 0), 0, 1),
        "onooh_cp": (onoo(0, 100), 0, 1),
        "onooh_tp": (onoo(180, 100), 0, 1),
        "onoo-_cis": (onoo(0), -1, 1),
        "onoo-_trans": (onoo(180), -1, 1),
        "onooco2-": (onooco2(180), -1, 1),
        "onooco2-_cis": (onooco2(0), -1, 1),
        "oh-": ([("O", 0, 0, 0), ("H", 0.97, 0, 0)], -1, 1),
        "co3--": (co3, -2, 1),
    }


def luminol_species():
    out = {}
    for name, sites in (("n2n3", ["n2", "n3"]), ("o1n3", ["o1", "n3"]),
                        ("n2o4", ["n2", "o4"]), ("o1o4", ["o1", "o4"])):
        out[f"lh2_{name}"] = (luminol(sites), 0, 1)
    for site in ("n2", "n3", "o1", "o4"):
        out[f"lh-_{site}"] = (luminol([site]), -1, 1)
        out[f"lh_rad_{site}"] = (luminol([site]), 0, 2)
    out["l_dq"] = (luminol([]), 0, 1)
    out["l_rad-"] = (luminol([]), -1, 2)
    out["lox_n2oh"] = (luminol_n2_hydroxy(), 0, 1)
    out["lox-_n2o"] = (luminol_n2_hydroxy()[:-1], -1, 1)
    out["lox_c8oh"] = (luminol_c8_hydroxy(), 0, 1)
    return out


def formula(atoms):
    counts = {}
    for a in atoms:
        counts[a[0]] = counts.get(a[0], 0) + 1
    order = sorted(counts, key=lambda e: (e != "C", e != "H", e))
    return "".join(f"{e}{counts[e] if counts[e] > 1 else ''}" for e in order)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=os.path.join(here, "xyz"))
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    rows = []
    for role, group in (("luminol", luminol_species()), ("small", small_species())):
        for name, (atoms, charge, mult) in group.items():
            path = os.path.join(args.out, f"{name}.xyz")
            with open(path, "w") as f:
                f.write(f"{len(atoms)}\n{name} charge={charge} mult={mult}\n")
                for el, x, y, z in atoms:
                    f.write(f"{el:2s} {x:10.4f} {y:10.4f} {z:10.4f}\n")
            rows.append([name, formula(atoms), charge, mult, role,
                         os.path.relpath(path, here),
                         f"{name}/opt-cosmo_def2-mTZVPP_r2scan-3c"])
    with open(os.path.join(here, "species.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["name", "formula", "charge", "mult", "role", "xyz", "dir"])
        w.writerows(rows)
    print(f"{len(rows)} species written")


if __name__ == "__main__":
    main()
