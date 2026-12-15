#!/usr/bin/env python3
"""Build the T2 functional benchmark table (errors vs CCSD(F12*)(T)).

Observables are electronic reaction energies (kcal/mol, gas phase, common
PBE0-D3/def2-TZVP geometries). Writes <bench>/bench_table.csv with columns
functional,observable,dft,ref,err,core_h and prints a summary with the
coupled-cluster D1 diagnostics of the species in each observable.

Usage: python3 bench_table.py [--bench DIR] [--out FILE]
"""
import argparse
import csv
import os
import re

HARTREE_KCAL = 627.509474
NCPUS = 8
D1_LIMIT = 0.05
FUNCTIONALS = ("pbe0", "b3-lyp", "hse06", "wb97x-d", "m06-2x", "wb97m-v",
               "r2scan-3c")
REACTIONS = {
    "R1_ONOOH_homolysis": ({"onooh_cc": 1}, {"oh_rad": 1, "no2_rad": 1}),
    "R1_HOOH_homolysis": ({"hooh": 1}, {"oh_rad": 2}),
    "R2_HAT_OH": ({"fh": 1, "oh_rad": 1}, {"fh_rad": 1, "h2o": 1}),
    "R2_HAT_NO2": ({"fh": 1, "no2_rad": 1}, {"fh_rad": 1, "hno2_trans": 1}),
    "R3_proton_transfer": ({"onooh_cc": 1, "hcoo-": 1},
                           {"onoo-_cis": 1, "hcooh": 1}),
}


def read(path):
    with open(path, errors="replace") as handle:
        return handle.read()


def read_dft_energy(path):
    """Total energy (Eh) from the last data line of a TURBOMOLE energy file."""
    rows = [line.split() for line in read(path).splitlines()
            if line.strip() and not line.startswith("$")]
    return float(rows[-1][1])


def parse_cc(text):
    """Return (CCSD(F12*)(T) energy, D1) from a ccsdf12 output; (T*) ignored."""
    energy = re.findall(r"Final CCSD\(F12\*\)\(T\) energy\s*:\s*(\S+)", text)
    d1 = re.findall(r"D1 diagnostic \(CCSD\)\s*:\s*(\S+)", text)
    if not energy or not d1 or "ccsdf12 : all done" not in text:
        raise ValueError("incomplete ccsdf12 output")
    return float(energy[-1]), float(d1[-1])


def reaction_energy(energies, reaction):
    """Products minus reactants, in kcal/mol."""
    reactants, products = reaction
    total = sum(n * energies[s] for s, n in products.items())
    total -= sum(n * energies[s] for s, n in reactants.items())
    return total * HARTREE_KCAL


def wall_seconds(text):
    """Sum of the 'total wall-time' entries of an output."""
    total = 0.0
    for match in re.finditer(r"total\s+wall-time\s*:\s*(.*)", text):
        units = {"days": 86400, "hours": 3600, "minutes": 60, "seconds": 1}
        for value, unit in re.findall(r"([\d.]+)\s*(days|hours|minutes|seconds)",
                                      match.group(1)):
            total += float(value) * units[unit]
    return total


def species_of(reaction):
    return sorted(set(reaction[0]) | set(reaction[1]))


RADICALS = ("oh_rad", "no2_rad", "fh_rad")


def build(bench, rohf=False):
    """Return (rows, d1 per species) for every functional and observable."""
    species = sorted({s for r in REACTIONS.values() for s in species_of(r)})
    ref, d1 = {}, {}
    for s in species:
        folder = "sp_ccsdt-f12-rohf" if rohf and s in RADICALS else "sp_ccsdt-f12"
        ref[s], d1[s] = parse_cc(read(os.path.join(bench, s, folder, "ccsdf12.out")))
    rows = []
    for func in FUNCTIONALS:
        energies, seconds = {}, {}
        for s in species:
            folder = os.path.join(bench, s, "sp_" + func)
            output = read(os.path.join(folder, "ridft.out"))
            if "ridft : all done" not in output:
                raise ValueError(f"{folder}: SCF not finished")
            energies[s] = read_dft_energy(os.path.join(folder, "energy"))
            seconds[s] = wall_seconds(output)
        for name, reaction in REACTIONS.items():
            dft = reaction_energy(energies, reaction)
            cc = reaction_energy(ref, reaction)
            core_h = sum(seconds[s] for s in species_of(reaction)) * NCPUS / 3600
            rows.append({"functional": func, "observable": name, "dft": dft,
                         "ref": cc, "err": dft - cc, "core_h": core_h})
    return rows, d1


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--bench", default=os.path.expanduser(
        "~/work_turbomole/luminol_onooh/_bench"))
    parser.add_argument("--rohf", action="store_true",
                        help="use the ROHF-based CC references for the radicals")
    parser.add_argument("--out", help="CSV path (default: <bench>/bench_table.csv)")
    args = parser.parse_args()
    rows, d1 = build(args.bench, args.rohf)
    out = args.out or os.path.join(
        args.bench, "bench_table_rohf.csv" if args.rohf else "bench_table.csv")
    with open(out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.3f}" if isinstance(v, float) else v
                             for k, v in row.items()})
    print(f"wrote {out}\n")
    names = list(REACTIONS)
    print(f"{'observable':22s} {'ref':>8s} " +
          " ".join(f"{f:>9s}" for f in FUNCTIONALS) + "  max D1")
    for name in names:
        sel = {r["functional"]: r for r in rows if r["observable"] == name}
        worst = max(d1[s] for s in species_of(REACTIONS[name]))
        flag = " >limit" if worst > D1_LIMIT else ""
        print(f"{name:22s} {sel[FUNCTIONALS[0]]['ref']:8.2f} " +
              " ".join(f"{sel[f]['err']:9.2f}" for f in FUNCTIONALS) +
              f"  {worst:.3f}{flag}")
    print("\nMAE (kcal/mol)")
    for label, keys in (("all", names),
                        ("R1+R3", [n for n in names if not n.startswith("R2")]),
                        ("R2 only", [n for n in names if n.startswith("R2")])):
        mae = [sum(abs(r["err"]) for r in rows
                   if r["functional"] == f and r["observable"] in keys) / len(keys)
               for f in FUNCTIONALS]
        print(f"{label:31s} " + " ".join(f"{m:9.2f}" for m in mae))


if __name__ == "__main__":
    main()
