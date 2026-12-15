#!/usr/bin/env python3
"""
Create the T1 job directories (r2SCAN-3c/def2-mTZVPP, COSMO-GCM water).

Starting geometry: the xtb-optimized structure when it exists and keeps the
connectivity of the hand-built guess; otherwise the guess itself (reported).

Usage:
    python3 prepare_t1.py [--only name1,name2] [--suffix _smoke]
Writes <species dir><suffix>/ under luminol_onooh/ and joblist_t1<suffix>.txt.
"""

import argparse
import csv
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(sys.argv[0]))  # data dir: where the script is invoked (symlink)
ROOT = os.path.dirname(HERE)
SETUP = os.path.expanduser("~/work_turbomole/scripts/setup_reaction_template.py")
RADII = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66}


def read_xyz(path):
    with open(path) as f:
        lines = f.read().split("\n")
    out = []
    for line in lines[2:2 + int(lines[0])]:
        el, x, y, z = line.split()[:4]
        out.append((el, float(x), float(y), float(z)))
    return out


def bonds(atoms, scale=1.25):
    """Covalent bonds as a set of index pairs."""
    found = set()
    for i, a in enumerate(atoms):
        for j in range(i + 1, len(atoms)):
            b = atoms[j]
            if math.dist(a[1:], b[1:]) < scale * (RADII[a[0]] + RADII[b[0]]):
                found.add((i, j))
    return found


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--only", help="comma-separated species names")
    ap.add_argument("--suffix", default="")
    args = ap.parse_args()
    with open(os.path.join(HERE, "species.csv")) as f:
        rows = list(csv.DictReader(f))
    if args.only:
        wanted = args.only.split(",")
        rows = [r for r in rows if r["name"] in wanted]
    jobs = []
    for row in rows:
        guess = os.path.join(HERE, row["xyz"])
        opt = os.path.join(HERE, "xtb", row["name"], "xtbopt.xyz")
        start, origin = guess, "guess"
        if os.path.isfile(opt):
            if bonds(read_xyz(opt)) == bonds(read_xyz(guess)):
                start, origin = opt, "xtb"
            else:
                print(f"WARNING {row['name']}: xtb changed connectivity, using guess")
        out = os.path.join(ROOT, row["dir"] + args.suffix)
        if not os.path.exists(out):
            subprocess.run(
                [sys.executable, SETUP, "--xyz", start, "--charge", row["charge"],
                 "--functional", "r2scan-3c", "--basis", "def2-mTZVPP",
                 "--ri", "rij", "--disp", "none", "--cosmo", "--scfconv", "8",
                 "--ricore", "2500", "--output-dir", out], check=True)
        jobs.append(f"{out} opt")
        print(f"{row['name']}: start={origin}")
    with open(os.path.join(HERE, f"joblist_t1{args.suffix}.txt"), "w") as f:
        f.write("\n".join(jobs) + "\n")
    print(f"{len(jobs)} directories ready")


if __name__ == "__main__":
    main()
