#!/usr/bin/env python3
"""Extrai (point,state,energy_eV,osc_len,osc_vel) dos escf.out de pastas P#### de um lote Wigner.
Uso: parse_escf_dump.py <dir_lote> <saida.csv>   (só pontos com DONE; sem FAILED)"""
import csv, os, re, sys
d, out = sys.argv[1], sys.argv[2]
rE = re.compile(r"Excitation energy / eV:\s+(\S+)")
rL = re.compile(r"length representation:\s+(\S+)")
rV = re.compile(r"velocity representation:\s+(\S+)")
rows, bad = [], []
for p in sorted(x for x in os.listdir(d) if x.startswith("P")):
    pd = os.path.join(d, p)
    f = os.path.join(pd, "escf.out")
    if not os.path.exists(os.path.join(pd, "DONE")) or not os.path.exists(f):
        bad.append(p); continue
    st, e, ov, ol, inosc = 0, None, None, None, False
    for line in open(f, errors="replace"):
        m = rE.search(line)
        if m:
            e = float(m.group(1)); st += 1; ov = ol = None; inosc = False; continue
        if "Oscillator strength:" in line: inosc = True; continue
        if inosc:
            m = rV.search(line)
            if m: ov = float(m.group(1)); continue
            m = rL.search(line)
            if m and e is not None and ov is not None:
                rows.append((p, st, e, float(m.group(1)), ov)); inosc = False
if bad: print("sem DONE/escf:", bad[:5], len(bad))
with open(out, "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["point","state","energy_eV","osc_len","osc_vel"]); w.writerows(rows)
print(out, len(rows), "linhas,", len({r[0] for r in rows}), "pontos")
