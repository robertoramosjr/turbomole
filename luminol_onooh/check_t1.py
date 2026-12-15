#!/usr/bin/env python3
"""
T1.3 validation: convergence, connectivity (start vs final), <S^2> of the
open-shell species and relative energies among isomers (same formula/charge/mult).

Usage:
    python3 check_t1.py            (reads species.csv, writes t1_summary.csv)
"""

import csv
import os
import re

from prepare_t1 import HERE, ROOT, bonds

BOHR = 0.529177210903
HARTREE_KCAL = 627.5095


def read_coord(path):
    atoms = []
    with open(path) as f:
        block = f.read().split("$coord", 1)[1].split("$", 1)[0]
    for line in block.split("\n")[1:]:
        p = line.split()
        if len(p) >= 4:
            atoms.append((p[3].capitalize(), *(float(v) * BOHR for v in p[:3])))
    return atoms


def read_xyz_start(directory):
    """Starting geometry: first frame of what define received (xtb or guess)."""
    with open(os.path.join(directory, "define_session.log"), errors="ignore") as f:
        f.read()
    name = os.path.basename(os.path.dirname(directory))
    for path in (os.path.join(HERE, "xtb", name, "xtbopt.xyz"),
                 os.path.join(HERE, "xyz", f"{name}.xyz")):
        if os.path.isfile(path):
            with open(path) as f:
                lines = f.read().split("\n")
            return [(p[0], *map(float, p[1:4]))
                    for p in (l.split() for l in lines[2:2 + int(lines[0])])]
    raise FileNotFoundError(name)


def last_energy(path):
    with open(path) as f:
        rows = [l.split() for l in f if re.match(r"^\s*\d+\s", l)]
    return float(rows[-1][1])


def last_s2(directory):
    for name in ("job.last", "ridft.out"):
        path = os.path.join(directory, name)
        if os.path.isfile(path):
            with open(path, errors="ignore") as f:
                found = re.findall(r"<S\*S>\s+([-\d.]+)", f.read())
            if found:
                return float(found[-1])
    return None


def main():
    with open(os.path.join(HERE, "species.csv")) as f:
        rows = list(csv.DictReader(f))
    out, groups = [], {}
    for row in rows:
        d = os.path.join(ROOT, row["dir"])
        if not os.path.isfile(os.path.join(d, "GEO_OPT_CONVERGED")):
            out.append([row["name"], "NOT_CONVERGED", "", "", ""])
            continue
        start, end = read_xyz_start(d), read_coord(os.path.join(d, "coord"))
        a, b = bonds(start), bonds(end)

        def names(pairs):
            return " ".join(f"{end[i][0]}{i + 1}-{end[j][0]}{j + 1}" for i, j in sorted(pairs))

        change = ""
        if a != b:
            change = f"lost[{names(a - b)}] new[{names(b - a)}]"
        e = last_energy(os.path.join(d, "energy"))
        s2 = last_s2(d) if row["mult"] != "1" else None
        out.append([row["name"], "OK", f"{e:.8f}", "" if s2 is None else f"{s2:.3f}", change])
        groups.setdefault((row["formula"], row["charge"], row["mult"]), []).append((e, row["name"]))
    with open(os.path.join(HERE, "t1_summary.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["name", "status", "energy_Eh", "S2", "bond_changes"])
        w.writerows(out)
    for r in out:
        if r[1] != "OK" or r[3] or r[4]:
            print(*r)
    print("-- relative electronic energies (kcal/mol, COSMO)")
    for key, members in groups.items():
        if len(members) > 1:
            members.sort()
            print(*key, " ".join(f"{n}:{(e - members[0][0]) * HARTREE_KCAL:.1f}"
                                 for e, n in members))


if __name__ == "__main__":
    main()
