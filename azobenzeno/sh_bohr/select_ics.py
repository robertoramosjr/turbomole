#!/usr/bin/env python3
"""Seleciona ICs do Wigner (estado S1) dentro da janela do laser.
Uso: select_ics.py --iso cis|trans --lam 420 [--w 0.05] [--n N --seed S] [--out DIR]
Regras: exclui P0000 (equilíbrio), exige P####/DONE e sem FAILED; sem corte de f (peso w=f gravado)."""
import argparse, csv, os, random
ap = argparse.ArgumentParser()
ap.add_argument("--iso", required=True, choices=["cis", "trans"]); ap.add_argument("--lam", type=float, required=True)
ap.add_argument("--w", type=float, default=0.05); ap.add_argument("--n", type=int, default=0); ap.add_argument("--seed", type=int, default=20261213)
ap.add_argument("--out", default=None)
a = ap.parse_args()
base = os.path.expanduser("~/work_turbomole/azobenzeno")
wdir = f"{base}/wigner-{a.iso}_def2-svp_camb3lyp"
elaser = 1239.84198 / a.lam
rows = []
for r in csv.DictReader(open(f"{base}/wigner_analysis/{a.iso}_dump.csv")):
    if int(r["state"]) != 1 or r["point"] == "P0000": continue
    p = r["point"]
    if not os.path.exists(f"{wdir}/{p}/DONE") or os.path.exists(f"{wdir}/{p}/FAILED"): continue
    e = float(r["energy_eV"])
    if abs(e - elaser) <= a.w: rows.append((p, e, float(r["osc_len"])))
if a.n and a.n < len(rows):
    random.Random(a.seed).shuffle(rows); rows = sorted(rows[:a.n])
out = a.out or f"{base}/sh_bohr/{a.iso}{int(a.lam)}"
os.makedirs(out, exist_ok=True)
with open(f"{out}/ics.csv", "w") as f:
    f.write("point,E_S1,f,w\n")
    for p, e, fo in rows: f.write(f"{p},{e:.5f},{fo:.6e},{fo:.6e}\n")
print(f"{a.iso} {a.lam} nm E_laser={elaser:.4f} W={a.w} N={len(rows)} (n={a.n} seed={a.seed}) -> {out}/ics.csv; f>0.1: {sum(1 for r in rows if r[2]>0.1)}")
