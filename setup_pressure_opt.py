#!/usr/bin/env python3
"""
setup_pressure_opt.py

Helpers for a GOSTSHYP hydrostatic-pressure series in TURBOMOLE (>= 8.0),
HSE06-D3(BJ)/def2-TZVP (Paper 1 settings, tight $statpt, Cartesian).

Subcommands (all act on a calculation directory):
    init      build the 0 GPa optimization directory from an XYZ (runs define)
    pressure  create a directory at P GPa seeded from a converged directory
    density   add $pop and a $pointval density cube grid to a control file

Usage:
    python3 ~/work_turbomole/scripts/setup_pressure_opt.py init --xyz mol.xyz --dir opt-p00gpa
    python3 ~/work_turbomole/scripts/setup_pressure_opt.py pressure --from opt-p00gpa --dir opt-p10gpa --gpa 10
    python3 ~/work_turbomole/scripts/setup_pressure_opt.py density --dir opt-p10gpa --spacing 0.1
"""

import argparse
import math
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
BOHR = 0.529177210903
STALE = ("grad", "hessian", "vibrational", "optinfo", "hessapprox", "subenergy",
         "pop", "pointval", "optimize", "statpt", "soes", "rpacor", "scfinstab",
         "cosmo", "cosmo_atoms", "cosmo_out", "scfiterlimit", "maxcor", "ricore",
         "actual", "last")

OPT_BLOCK = """$scfiterlimit 1500
$maxcor 500 MiB per_core
$ricore 1500
$optimize
   internal   off
   redundant  off
   cartesian  on
$statpt
   threchange   1.0d-7
   thrmaxgrad   5.0d-4
   thrrmsgrad   2.0d-4
   thrmaxdispl  5.0d-4
   thrrmsdispl  2.0d-4
"""


def drop_groups(text, names):
    """Remove whole data groups ('$name' line plus its continuation lines)."""
    out, skip = [], False
    for line in text.splitlines():
        if line.startswith("$"):
            skip = line[1:].split()[0] in names if len(line) > 1 else False
        if not skip:
            out.append(line)
    return "\n".join(out) + "\n"


def insert(text, block):
    if "\n$end" not in text:
        raise RuntimeError("control has no $end")
    return text.replace("\n$end", "\n" + block.rstrip("\n") + "\n$end", 1)


def check_control(text):
    for needle in ("hse06", "$senex", "$rij", "$disp3", "$scfiterlimit 1500", "$statpt"):
        if needle not in text:
            raise RuntimeError(f"control is missing {needle!r}")


def coord_to_xyz(coord, xyz):
    rows, inside = [], False
    for line in Path(coord).read_text().splitlines():
        if line.startswith("$"):
            inside = line.startswith("$coord")
            continue
        f = line.split()
        if inside and f:
            xyzs = " ".join(f"{float(v) * BOHR:.10f}" for v in f[:3])
            rows.append(f"{f[3].capitalize()} {xyzs}")
    Path(xyz).write_text(f"{len(rows)}\nfrom coord\n" + "\n".join(rows) + "\n")


def formula(xyz):
    lines = Path(xyz).read_text().splitlines()
    count = Counter(l.split()[0].capitalize() for l in lines[2:2 + int(lines[0])])
    order = [e for e in ("C", "H") if e in count] + sorted(set(count) - {"C", "H"})
    return "".join(e + (str(count[e]) if count[e] > 1 else "") for e in order)


def cmd_init(args):
    target = Path(args.dir)
    with tempfile.TemporaryDirectory(dir=".") as tmp:
        if args.coord:
            xyz = Path(tmp) / "from_coord.xyz"
            coord_to_xyz(args.coord, xyz)
        else:
            xyz = Path(args.xyz)
        found = formula(xyz)
        print(f"input formula: {found}")
        if args.formula and found != args.formula:
            raise SystemExit(f"input is {found}, expected {args.formula}")
        subprocess.run(
            [sys.executable, str(HERE / "scripts" / "setup_hse06_tzvp_template.py"),
             "--xyz", str(xyz.resolve()), "--charge", str(args.charge),
             "--output-dir", str(target)], check=True)
    control = target / "control"
    text = drop_groups(control.read_text(), STALE)
    text = insert(text, OPT_BLOCK)
    check_control(text)
    control.write_text(text)


def cmd_pressure(args):
    src, dst = Path(args.source), Path(args.dir)
    if dst.exists():
        raise FileExistsError(f"{dst} already exists")
    dst.mkdir(parents=True)
    for name in ("control", "coord", "basis", "auxbasis", "mos"):
        shutil.copy(src / name, dst / name)
    keep = [n for n in STALE if n not in ("optimize", "statpt", "scfiterlimit", "maxcor", "ricore")]
    text = drop_groups((dst / "control").read_text(), keep)
    if args.gpa > 0:
        # outer iswig radii avoid negative GOSTSHYP amplitudes (artepillin C: routf 0.25
        # failed during the 10 GPa optimization; 0.45 passed single points at 10/60 GPa)
        text = insert(text, f"$cosmo\n   outeriswigs\n   routf= 0.45\n   gauss\n   pressure gpa= {args.gpa:g}")
    check_control(text)
    (dst / "control").write_text(text)


def read_coord(path):
    atoms, inside = [], False
    for line in Path(path).read_text().splitlines():
        if line.startswith("$"):
            inside = line.startswith("$coord")
            continue
        if inside and line.split():
            atoms.append([float(v) for v in line.split()[:3]])
    if not atoms:
        raise RuntimeError(f"no atoms in {path}")
    return atoms


def cmd_density(args):
    d = Path(args.dir)
    atoms = read_coord(d / "coord")
    lo = [min(a[i] for a in atoms) - args.margin for i in range(3)]
    hi = [max(a[i] for a in atoms) + args.margin for i in range(3)]
    # TM 8.0.1 applies the "origin" line with x and z swapped (verified
    # 2026-12-04), so the box is centred on 0 0 0 and made wide enough.
    halves = [max(abs(l), abs(h)) for l, h in zip(lo, hi)]
    lines = ["$pop mulliken loewdin nbo paboon", "$pointval fmt=cub"]
    for i in range(3):
        half = halves[i]
        npts = math.ceil(2 * half / args.spacing) + 1
        vec = " ".join("1" if j == i else "0" for j in range(3))
        lines.append(f" grid{i + 1} vector {vec} range {-half:.4f},{half:.4f} points {npts}")
    lines.append(" origin 0.0 0.0 0.0")
    control = d / "control"
    text = drop_groups(control.read_text(), ("pop", "pointval"))
    control.write_text(insert(text, "\n".join(lines)))


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("init")
    g = s.add_mutually_exclusive_group(required=True)
    g.add_argument("--xyz")
    g.add_argument("--coord", help="Turbomole coord file")
    s.add_argument("--formula", help="abort unless the input has this formula, e.g. C19H24O3")
    s.add_argument("--dir", required=True)
    s.add_argument("--charge", type=int, default=0)
    s.set_defaults(func=cmd_init)
    s = sub.add_parser("pressure")
    s.add_argument("--from", dest="source", required=True)
    s.add_argument("--dir", required=True)
    s.add_argument("--gpa", type=float, required=True)
    s.set_defaults(func=cmd_pressure)
    s = sub.add_parser("density")
    s.add_argument("--dir", required=True)
    s.add_argument("--spacing", type=float, default=0.1, help="bohr")
    s.add_argument("--margin", type=float, default=7.0, help="bohr")
    s.set_defaults(func=cmd_density)
    args = p.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
