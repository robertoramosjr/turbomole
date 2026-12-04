#!/usr/bin/env python3
"""
analyze_pressure_series.py

Collects the results of a GOSTSHYP pressure series (job_pressure_series.sh):
per pressure, energy, HOMO-LUMO gap, cavity volume, Bader electron count
(grid sanity check), bond lengths with shared electron numbers (PABOON) and
atomic charges (Bader, NPA, Mulliken). Writes summary.csv, bonds.csv and
charges.csv into the series directory.

Usage (from the series directory):
    python3 ~/work_turbomole/scripts/analyze_pressure_series.py [--dir .]
"""

import argparse
import csv
import math
import re
from pathlib import Path

BOHR = 0.529177210903
Z = {"h": 1, "c": 6, "n": 7, "o": 8}
RADIUS = {"h": 0.31, "c": 0.76, "n": 0.71, "o": 0.66}  # covalent, angstrom


def read_coord(path):
    atoms, inside = [], False
    for line in path.read_text().splitlines():
        if line.startswith("$"):
            inside = line.startswith("$coord")
            continue
        f = line.split()
        if inside and f:
            atoms.append((f[3].lower(), [float(v) * BOHR for v in f[:3]]))
    return atoms


def topology(atoms):
    """Covalent bonds (i, j), 0-based, from a distance criterion."""
    return [(i, j) for i in range(len(atoms)) for j in range(i + 1, len(atoms))
            if math.dist(atoms[i][1], atoms[j][1]) < 1.25 * (RADIUS[atoms[i][0]] + RADIUS[atoms[j][0]])]


def section(text, start):
    k = text.find(start)
    if k < 0:
        raise ValueError(f"section {start!r} not found")
    return text[k:]


def npa_charges(text, n):
    block = section(text, "Summary of Natural Population Analysis")
    rows = re.findall(r"^\s*(\d+)\s+[a-z]+\s+(-?\d+\.\d+)(?:\s+-?\d+\.\d+){4}\s*$", block, re.M)
    return [float(q) for _, q in rows[:n]]


def mulliken_charges(text, n):
    block = section(text, "atomic populations from total density")
    rows = re.findall(r"^\s*\d+\s?[a-z]+\s+(-?\d+\.\d+)\s", block, re.M)
    return [float(q) for q in rows[:n]]


def shared_electrons(text):
    rows = re.findall(r"shared electron number for the pair\s+(\d+)\s+\w+\s+-\s+(\d+)\s+\w+\s+=\s+(-?\d+\.\d+)", text)
    return {tuple(sorted((int(i) - 1, int(j) - 1))): float(s) for i, j, s in rows}


def bader(path, atoms):
    text = path.read_text()
    pops = [float(l.split()[4]) for l in text.splitlines() if re.match(r"^\s*\d+\s", l)]
    total = float(re.search(r"NUMBER OF ELECTRONS:\s+(\S+)", text).group(1))
    return [Z[a[0]] - p for a, p in zip(atoms, pops)], total


def collect(d):
    atoms = read_coord(d / "coord")
    from bond_field_analysis import Cube, check_alignment  # imports this module
    check_alignment(Cube(d / "td.cub"), atoms)
    proper = (d / "proper.out").read_text()
    tight = (d / "ridft_tight.out").read_text()
    n = len(atoms)
    qb, electrons = bader(d / "ACF.dat", atoms)
    charges = {"bader": qb, "npa": npa_charges(proper, n), "mulliken": mulliken_charges(proper, n)}
    for name, q in charges.items():
        if len(q) != n:
            raise ValueError(f"{d}: parsed {len(q)} {name} charges for {n} atoms")
    energy = [l.split() for l in (d / "energy").read_text().splitlines() if not l.startswith("$")][-1]
    gap = re.search(r"HOMO-LUMO gap:.*?\+?(-?\d+\.\d+)\s+eV", proper)
    volume = re.findall(r"volume:\s+(\d+\.\d+)", tight)
    summary = {
        "energy_hartree": float(energy[1]),
        "gap_eV": float(gap.group(1)),
        "cavity_volume_bohr3": float(volume[-1]) if volume else "",
        "bader_electrons": electrons,
        "bader_electron_error": round(electrons - sum(Z[a[0]] for a in atoms), 4),
    }
    return atoms, summary, charges, shared_electrons(proper)


def write(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    p.add_argument("--dir", default=".")
    root = Path(p.parse_args().dir)
    runs = sorted((int(re.match(r"opt-p(\d+)gpa", d.name).group(1)), d)
                  for d in root.glob("opt-p*gpa*") if (d / ".stages" / "density").exists())
    if not runs:
        raise SystemExit("no finished pressure points found")
    summaries, bonds, charges = [], [], []
    reference = None
    for gpa, d in runs:
        atoms, summary, q, sen = collect(d)
        topo = topology(atoms)
        if reference is None:
            reference = set(topo)
        elif set(topo) != reference:
            new = [(i + 1, j + 1) for i, j in set(topo) - reference]
            lost = [(i + 1, j + 1) for i, j in reference - set(topo)]
            print(f"WARNING {gpa} GPa: connectivity changed, new {new}, lost {lost}")
        if abs(summary["bader_electron_error"]) > 0.001 * summary["bader_electrons"]:
            print(f"WARNING {gpa} GPa: cube misses {summary['bader_electron_error']} electrons")
        if summary["gap_eV"] < 1.0:
            print(f"WARNING {gpa} GPa: gap < 1 eV, run the stability gate")
        summaries.append({"gpa": gpa, **summary})
        for i, j in sorted(reference | set(topo)):
            bonds.append({"gpa": gpa, "i": i + 1, "j": j + 1, "pair": f"{atoms[i][0]}-{atoms[j][0]}",
                          "length_angstrom": round(math.dist(atoms[i][1], atoms[j][1]), 5),
                          "sen": sen.get((i, j), "")})
        for k, a in enumerate(atoms):
            charges.append({"gpa": gpa, "atom": k + 1, "element": a[0],
                            **{name: round(v[k], 5) for name, v in q.items()}})
    write(root / "summary.csv", summaries)
    write(root / "bonds.csv", bonds)
    write(root / "charges.csv", charges)
    for s in summaries:
        print(s)


if __name__ == "__main__":
    main()
