#!/usr/bin/env python3
"""
bond_field_analysis.py

Real-space bond analysis of a molecule, following the observables used for
periodic ice VII/VIII (ELF, density profiles, charge in a central cylinder,
decomposition by occupied states), applied to every covalent bond.

Subcommands:
    prepare  write $pointval (ELF, density, valence MOs as cubes) into the
             control file of a copy of a converged TURBOMOLE directory
    analyze  after `ridft -proper`, read the cubes and write CSV files:
             bond_fields.csv, bond_profiles.csv, h_geometry.csv,
             mo_bonds.csv, mo_groups.csv

Definitions
    cylinder   centred on the bond midpoint, length 0.50 A, radius 0.15-0.30 A
    eta        (Q/V_cyl) / (N_val/V_mol); V_mol = volume with rho > 0.001 a.u.
               (replaces the unit-cell average of the periodic analysis)
    asymmetry  100 sum|f(s)-f(1-s)| / (2 sum f), 0.2 <= s <= 0.8
    A_g        100 (d_long-d_short)/(d_long+d_short), H and its two nearest O
    R_G        (Q_G/Q_valence) / (N_G/N_val) for an energy window G

Usage:
    python3 ~/work_turbomole/scripts/bond_field_analysis.py prepare --dir fields
    python3 ~/work_turbomole/scripts/bond_field_analysis.py analyze --dir fields --gpa 60
"""

import argparse
import csv
import math
import re
from pathlib import Path

import numpy as np

from analyze_pressure_series import read_coord as read_atoms, topology
from setup_pressure_opt import cmd_density, drop_groups, insert

BOHR = 0.529177210903
HARTREE_EV = 27.211386245988
CORE_ORBITALS = {"h": 0, "c": 1, "n": 1, "o": 1}
Z = {"h": 1, "c": 6, "n": 7, "o": 8}
RADII = (0.15, 0.20, 0.25, 0.30)   # angstrom
LENGTH = 0.50                      # angstrom
REF_RADIUS = 0.25


def electron_counts(atoms):
    """(occupied orbitals, core orbitals) of a neutral closed-shell molecule."""
    electrons = sum(Z[a[0]] for a in atoms)
    if electrons % 2:
        raise ValueError("odd electron count: closed-shell analysis only")
    return electrons // 2, sum(CORE_ORBITALS[a[0]] for a in atoms)


def prepare(args):
    d = Path(args.dir)
    occupied, core = electron_counts(read_atoms(d / "coord"))
    cmd_density(argparse.Namespace(dir=str(d), spacing=args.spacing, margin=args.margin))
    control = d / "control"
    text = control.read_text()
    block = text[text.index("$pointval"):]
    grid = [l for l in block.splitlines()[1:5]]
    new = [f"$pointval elf dens mo {core + 1}-{occupied} fmt=cub"] + grid
    text = drop_groups(text, ("pointval", "pop", "actual"))
    control.write_text(insert(text, "\n".join(new)))
    print(f"valence orbitals {core + 1}-{occupied}, grid {args.spacing} bohr")


class Cube:
    def __init__(self, path):
        with open(path) as f:
            f.readline(), f.readline()
            head = f.readline().split()
            natoms = int(head[0])
            self.origin = np.array(head[1:4], float)
            self.n, step = [], []
            for _ in range(3):
                row = f.readline().split()
                self.n.append(abs(int(row[0])))
                step.append([float(v) for v in row[1:4]])
            step = np.array(step)
            if np.any(np.abs(step - np.diag(np.diag(step))) > 1e-8):
                raise ValueError(f"{path}: grid is not orthogonal along x, y, z")
            self.step = np.diag(step)
            for _ in range(abs(natoms)):
                f.readline()
            if natoms < 0:
                f.readline()
            data = np.fromstring(f.read(), sep=" ")
        if data.size != np.prod(self.n):
            raise ValueError(f"{path}: {data.size} values for grid {self.n}")
        self.data = data.reshape(self.n)

    def at(self, points):
        """Trilinear interpolation at points (N, 3) in bohr."""
        t = (points - self.origin) / self.step
        i = np.floor(t).astype(int)
        if np.any(i < 0) or np.any(i > np.array(self.n) - 2):
            raise ValueError("point outside the cube grid")
        w = t - i
        out = np.zeros(len(points))
        for corner in np.ndindex(2, 2, 2):
            weight = np.prod(np.where(corner, w, 1 - w), axis=1)
            j = i + corner
            out += weight * self.data[j[:, 0], j[:, 1], j[:, 2]]
        return out

    @property
    def voxel(self):
        return float(np.prod(self.step))


def check_alignment(dens, atoms):
    """The density at every C/N/O nucleus must be core-like, otherwise the
    cube grid is displaced with respect to the coordinates."""
    heavy = np.array([a[1] for a in atoms if a[0] != "h"]) / BOHR
    lowest = dens.at(heavy).min()
    if lowest < 15:
        raise SystemExit(f"cube misaligned with coord: density {lowest:.3f} a.u. at a heavy nucleus")


def cylinder(a, b, radius, length):
    """Midpoint quadrature (20 axial x 20 r^2 x 40 angular). a, b in bohr.
    Returns points and the (equal) volume weight in bohr^3."""
    axis = (b - a) / np.linalg.norm(b - a)
    helper = np.array([1.0, 0, 0]) if abs(axis[0]) < 0.9 else np.array([0, 1.0, 0])
    u = np.cross(axis, helper)
    u /= np.linalg.norm(u)
    v = np.cross(axis, u)
    z = (np.arange(20) + 0.5) / 20 * length - length / 2
    r = radius * np.sqrt((np.arange(20) + 0.5) / 20)
    phi = (np.arange(40) + 0.5) / 40 * 2 * math.pi
    z, r, phi = (g.ravel() for g in np.meshgrid(z, r, phi, indexing="ij"))
    points = ((a + b) / 2 + np.outer(z, axis)
              + np.outer(r * np.cos(phi), u) + np.outer(r * np.sin(phi), v))
    return points, math.pi * radius ** 2 * length / points.shape[0]


def asymmetry(s, f):
    window = (s >= 0.2 - 1e-9) & (s <= 0.8 + 1e-9)
    return float(100 * np.abs(f - f[::-1])[window].sum() / (2 * f[window].sum()))


def orbital_energies(path):
    found = re.findall(r"^\s*(\d+)\s+a\s+eigenvalue=(\S+)", path.read_text(), re.M)
    return {int(i): float(e.replace("D", "E")) * HARTREE_EV for i, e in found}


def write(path, rows):
    if rows:
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)


def find_cubes(d):
    """Classify the cube files written by ridft -proper."""
    elf, dens, orbitals = None, None, {}
    for p in sorted(d.glob("*.cub")):
        name = p.stem.lower()
        m = re.fullmatch(r"(\d+)a(?:_a)?", name) or re.fullmatch(r"(\d+)[._]?a", name)
        if name == "te" or "elf" in name:
            elf = p
        elif name == "td":
            dens = p
        elif m:
            orbitals[int(m.group(1))] = p
    if elf is None or dens is None:
        raise SystemExit(f"ELF/density cube not found in {d}: {[p.name for p in d.glob('*.cub')]}")
    return elf, dens, orbitals


def analyze(args):
    d = Path(args.dir)
    atoms = read_atoms(d / "coord")  # angstrom
    pos = [np.array(a[1]) / BOHR for a in atoms]
    occupied, core = electron_counts(atoms)
    n_val = 2 * (occupied - core)
    elf_path, dens_path, orbitals = find_cubes(d)
    missing = sorted(set(range(core + 1, occupied + 1)) - set(orbitals))
    if missing:
        raise SystemExit(f"missing orbital cubes {missing[:5]}...; found {[p.name for p in d.glob('*.cub')][:8]}")
    elf, dens = Cube(elf_path), Cube(dens_path)
    check_alignment(dens, atoms)
    undefined = np.isnan(elf.data)  # TURBOMOLE writes NaN where the density is zero
    if np.any(dens.data[undefined] > 1e-8):
        raise SystemExit("ELF is NaN where the density is not negligible")
    elf.data[undefined] = 0.0
    v_mol = float((dens.data > 0.001).sum()) * dens.voxel
    mean_density = n_val / v_mol

    bonds, fields, profiles, cylinders = topology(atoms), [], [], {}
    s = np.linspace(0, 1, 501)
    for i, j in bonds:
        a, b = pos[i], pos[j]
        label = f"{atoms[i][0]}{i + 1}-{atoms[j][0]}{j + 1}"
        line = a + np.outer(s, b - a)
        fe, fd = elf.at(line), dens.at(line)
        inner = np.where((s >= 0.2) & (s <= 0.8))[0]
        top = inner[np.argmax(fe[inner])]
        row = {"gpa": args.gpa, "bond": label, "length_A": round(float(np.linalg.norm(b - a)) * BOHR, 5),
               "elf_mid": fe[250], "elf_axis_max": fe[top], "s_elf_max": s[top],
               "elf_axis_min": fe[inner].min(), "rho_mid_e_A3": fd[250] / BOHR ** 3,
               "elf_asym_pct": asymmetry(s, fe), "rho_asym_pct": asymmetry(s, fd)}
        for radius in RADII:
            points, weight = cylinder(a, b, radius / BOHR, LENGTH / BOHR)
            q = float(dens.at(points).sum() * weight)
            volume = weight * len(points)
            row[f"Q_r{radius:.2f}"] = q
            row[f"eta_r{radius:.2f}"] = (q / volume) / mean_density
            if radius == REF_RADIUS:
                cylinders[label] = (points, weight)
        fields.append(row)
        profiles += [{"gpa": args.gpa, "bond": label, "s": round(float(x), 4), "elf": e, "rho_e_A3": r / BOHR ** 3}
                     for x, e, r in zip(s, fe, fd)]

    geometry = []
    oxygens = [k for k, a in enumerate(atoms) if a[0] == "o"]
    for k, a in enumerate(atoms):
        if a[0] != "h" or len(oxygens) < 2:
            continue
        near = sorted((math.dist(a[1], atoms[o][1]), o) for o in oxygens)
        if near[0][0] > 1.3:
            continue
        (ds, o1), (dl, o2) = near[:2]
        geometry.append({"gpa": args.gpa, "h": k + 1, "o_short": o1 + 1, "o_long": o2 + 1,
                         "d_short_A": ds, "d_long_A": dl, "A_g_pct": 100 * (dl - ds) / (dl + ds),
                         "oo_A": math.dist(atoms[o1][1], atoms[o2][1])})

    energies = orbital_energies(d / "mos")
    homo = energies[occupied]
    per_mo = []
    for index in range(core + 1, occupied + 1):
        cube = Cube(orbitals[index])
        for label, (points, weight) in cylinders.items():
            q = float(2 * (cube.at(points) ** 2).sum() * weight)
            per_mo.append({"gpa": args.gpa, "mo": index, "energy_eV": energies[index],
                           "e_minus_homo_eV": energies[index] - homo, "bond": label, "Q_r0.25": q})

    edges = [-math.inf] + sorted(args.windows) + [math.inf]
    groups = []
    for label in cylinders:
        mine = [r for r in per_mo if r["bond"] == label]
        total = sum(r["Q_r0.25"] for r in mine)
        full = next(r for r in fields if r["bond"] == label)[f"Q_r{REF_RADIUS:.2f}"]
        for low, high in zip(edges, edges[1:]):
            inside = [r for r in mine if low <= r["e_minus_homo_eV"] < high]
            q = sum(r["Q_r0.25"] for r in inside)
            n = 2 * len(inside)
            groups.append({"gpa": args.gpa, "bond": label, "window_eV": f"[{low},{high})",
                           "electrons": n, "Q": q, "local_share_pct": 100 * q / total,
                           "molecule_share_pct": 100 * n / n_val,
                           "R_G": (q / total) / (n / n_val) if n else "",
                           "valence_over_total": total / full})

    write(d / "bond_fields.csv", fields)
    write(d / "bond_profiles.csv", profiles)
    write(d / "h_geometry.csv", geometry)
    write(d / "mo_bonds.csv", per_mo)
    write(d / "mo_groups.csv", groups)
    ratios = [g["valence_over_total"] for g in groups]
    print(f"{len(bonds)} bonds; V_mol {v_mol:.1f} bohr^3; valence-orbital sum / total density "
          f"in cylinders: {min(ratios):.3f}-{max(ratios):.3f}")
    print(f"ELF range {elf.data.min():.3f}-{elf.data.max():.3f}")


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("prepare")
    s.add_argument("--dir", required=True)
    s.add_argument("--spacing", type=float, default=0.12, help="bohr")
    s.add_argument("--margin", type=float, default=6.0, help="bohr")
    s.set_defaults(func=prepare)
    s = sub.add_parser("analyze")
    s.add_argument("--dir", required=True)
    s.add_argument("--gpa", type=float, required=True)
    s.add_argument("--windows", type=float, nargs="*", default=[-12.0, -8.0, -4.0],
                   help="window edges, eV relative to the HOMO")
    s.set_defaults(func=analyze)
    args = p.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
