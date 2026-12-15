#!/usr/bin/env python3
"""
Guess geometry for the H-atom-transfer TS HC(O)NH(NH2) + NO2 -> HC(O)N.NH2 + HONO.

Atom order (used by job_ts_hat.sh): 1 C, 2 O, 3 H, 4 N(donor), 5 H(transferred),
6 N, 7 H, 8 H, 9 O(acceptor), 10 N, 11 O. N-H and H-O are both 1.25 A, linear.

Usage:
    python3 build_ts_guess.py --output guess.xyz
"""

import argparse
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build_species import place  # noqa: E402


def guess():
    c, o, hc = [0.0, 0.0, 0.0], [-0.62, 1.05, 0.0], [-0.55, -0.95, 0.0]
    nd = [1.35, 0.0, 0.0]
    n2, h7, h8 = [2.08, -1.20, 0.0], [2.68, -1.22, 0.82], [1.50, -2.02, 0.10]
    u = [0.498, 0.867, 0.0]
    h = [nd[i] + 1.25 * u[i] for i in range(3)]
    oa = [nd[i] + 2.50 * u[i] for i in range(3)]
    # H is collinear with N and O, so dihedrals are referenced to C
    n = place(oa, h, c, 1.30, 108, 90)
    ot = place(n, oa, h, 1.20, 113, 180)
    els = ["C", "O", "H", "N", "H", "N", "H", "H", "O", "N", "O"]
    return list(zip(els, [c, o, hc, nd, h, n2, h7, h8, oa, n, ot]))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()
    atoms = guess()
    with open(args.output, "w") as f:
        f.write(f"{len(atoms)}\nHAT TS guess\n")
        for el, p in atoms:
            f.write(f"{el:2s} {p[0]:10.4f} {p[1]:10.4f} {p[2]:10.4f}\n")


if __name__ == "__main__":
    main()
