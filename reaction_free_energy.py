#!/usr/bin/env python3
"""
Reaction free energies (1 M solutes, 55.34 M water) from Turbomole job dirs,
with atom/charge balance checks and pH-dependent rate constants.

species.csv  : name,formula,charge,mult,role,xyz,dir[,sigma]
reactions.csv: route,label,reactants,products   (e.g. "lh-_n3+onooh_cc", "2*h2o")
Per species the directory must hold `energy`, `vibspectrum` and
thermo_freeh/freeh.out (as written by job_tm_reaction.sh).

Usage:
    python3 reaction_free_energy.py --species species.csv --reactions reactions.csv \
        [--root DIR] [--subdir opt-freq-...] --out dG_rotas.csv
"""

import argparse
import csv
import math
import os
import re
from collections import Counter

from qrrho_correction import qrrho_correction, read_vibspectrum

HARTREE_KCAL = 627.5095
R_KCAL = 8.31446261815324 / 4184.0
T_STD = 298.15
KBT_H = 1.380649e-23 * T_STD / 6.62607015e-34
V_GAS_L = 24.79  # molar volume at 1 bar, 298.15 K
WATER_M = 55.34


def parse_formula(formula):
    out = Counter()
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula):
        out[el] += int(n or 1)
    return out


def parse_side(text):
    out = {}
    for term in text.split("+"):
        # species names may end in '-' but never contain '+'
        coef, star, name = term.strip().partition("*")
        if not star:
            coef, name = "1", coef
        out[name] = out.get(name, 0) + int(coef)
    return out


def check_balance(reactants, products, species):
    totals = []
    for side in (reactants, products):
        atoms, charge = Counter(), 0
        for name, coef in side.items():
            for el, n in parse_formula(species[name]["formula"]).items():
                atoms[el] += coef * n
            charge += coef * int(species[name]["charge"])
        totals.append((atoms, charge))
    if totals[0] != totals[1]:
        raise ValueError(f"unbalanced: {reactants} -> {products}: {totals}")


def species_G(e_h, chempot_kjmol, qrrho_kcal, conc_M, sigma=1):
    """G in kcal/mol. freeh chem.pot. is at 1 bar; sigma adds RT ln(sigma)."""
    rt = R_KCAL * T_STD
    return (e_h * HARTREE_KCAL + chempot_kjmol / 4.184 + qrrho_kcal
            + rt * math.log(V_GAS_L * conc_M) + rt * math.log(sigma))


def fractions(pH, pkas):
    """Fractions of each protonation state, most protonated first."""
    terms, acc = [1.0], 1.0
    for pka in pkas:
        acc *= 10 ** (pH - pka)
        terms.append(acc)
    total = sum(terms)
    return [t / total for t in terms]


def k_obs(pH, paths):
    """Sum of microscopic paths weighted by speciation.

    path = {"order": 1|2, "dG_act": kcal/mol, "reactants": [(pkas, index), ...]}
    """
    orders = {p["order"] for p in paths}
    if len(orders) != 1:
        raise ValueError(f"mixed reaction orders {orders}: report them separately")
    total = 0.0
    for p in paths:
        if len(p["reactants"]) != p["order"]:
            raise ValueError("number of reactants must equal the order")
        k = KBT_H * math.exp(-p["dG_act"] / (R_KCAL * T_STD))
        for pkas, index in p["reactants"]:
            k *= fractions(pH, pkas)[index]
        total += k
    return total


def dG_eff(pH, paths):
    return R_KCAL * T_STD * math.log(KBT_H / k_obs(pH, paths))


def read_species_G(row, root, subdir):
    d = os.path.join(root, row["name"], subdir) if subdir else os.path.join(root, row["dir"])
    with open(os.path.join(d, "energy")) as f:
        energy = [float(l.split()[1]) for l in f if re.match(r"^\s*\d+\s", l)][-1]
    with open(os.path.join(d, "thermo_freeh", "freeh.out")) as f:
        text = f.read()
    m = re.search(r"^\s*298\.15\s+\S+\s+\S+\s+\S+\s+\S+\s+(-?[\d.]+)", text, re.MULTILINE)
    if not m:
        raise ValueError(f"no 298.15 K chem.pot. row in {d}")
    corr = qrrho_correction(read_vibspectrum(os.path.join(d, "vibspectrum")))
    conc = WATER_M if row["name"] == "h2o" else 1.0
    return species_G(energy, float(m.group(1)), corr, conc, int(row.get("sigma") or 1))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--species", required=True)
    ap.add_argument("--reactions", required=True)
    ap.add_argument("--root", default=None, help="default: parent of the species.csv directory")
    ap.add_argument("--subdir", default=None, help="job subdirectory replacing the csv 'dir'")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    root = args.root or os.path.dirname(os.path.dirname(os.path.abspath(args.species)))
    with open(args.species) as f:
        species = {r["name"]: r for r in csv.DictReader(f)}
    cache, out = {}, []
    with open(args.reactions) as f:
        for r in csv.DictReader(f):
            left, right = parse_side(r["reactants"]), parse_side(r["products"])
            check_balance(left, right, species)
            for name in (*left, *right):
                if name not in cache:
                    cache[name] = read_species_G(species[name], root, args.subdir)
            dg = (sum(c * cache[n] for n, c in right.items())
                  - sum(c * cache[n] for n, c in left.items()))
            out.append([r["route"], r["label"], r["reactants"], r["products"], f"{dg:.2f}"])
    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["route", "label", "reactants", "products", "dG_kcal"])
        w.writerows(out)
    print(f"{len(out)} reactions written to {args.out}")


if __name__ == "__main__":
    main()
