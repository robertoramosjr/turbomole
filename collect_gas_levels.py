#!/usr/bin/env python3
"""Gather vertical Delta-SCF IP/EA, PBE HOMO/LUMO and vacuum level into one table.

Usage: collect_gas_levels.py --root DIR [--vacuum A4_trans_thiolH_vh_vacuo.txt]
Reads DIR/{neutro,cation,anion}/ridft.out and DIR/ref_pbe/*.pdos. Writes DIR/levels.json
and DIR/levels.csv. Without --vacuum (or DIR/ref_pbe/*_vacuo.txt) the shifts stay empty.
Shifts exclude the image-charge term.
"""
import argparse, csv, glob, json, os, re

HA = 27.211386


def scf_energy(path):
    if not os.path.exists(path):
        return None
    hits = re.findall(r"\|\s*total energy\s*=\s*(-?\d+\.\d+)", open(path).read())
    return float(hits[-1]) if hits else None


def s2(path):
    if not os.path.exists(path):
        return None
    hits = re.findall(r"<S\*S>\s*[:=]?\s*(-?\d+\.\d+)", open(path).read())
    return float(hits[-1]) if hits else None


def homo_lumo(path):
    homo = lumo = None
    for line in open(path):
        p = line.split()
        if not line.startswith("#") and len(p) > 3:
            e, occ = float(p[1]) * HA, float(p[2])
            if occ > 1.0:
                homo = e
            elif lumo is None:
                lumo = e
    return homo, lumo


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", required=True)
    ap.add_argument("--vacuum")
    a = ap.parse_args()
    out = {}
    e = {s: scf_energy(os.path.join(a.root, s, "ridft.out")) for s in ("neutro", "cation", "anion")}
    out.update({"E_%s_Ha" % k: v for k, v in e.items()})
    for s in ("cation", "anion"):
        out["S2_" + s] = s2(os.path.join(a.root, s, "ridft.out"))
    n = e["neutro"]
    out["IP_eV"] = (e["cation"] - n) * HA if n and e["cation"] else None
    out["EA_eV"] = (n - e["anion"]) * HA if n and e["anion"] else None
    pdos = glob.glob(os.path.join(a.root, "ref_pbe", "*.pdos"))
    out["HOMO_PBE_eV"], out["LUMO_PBE_eV"] = homo_lumo(pdos[0]) if pdos else (None, None)
    vac = a.vacuum or next(iter(glob.glob(os.path.join(a.root, "ref_pbe", "*_vacuo.txt"))), None)
    v = None
    if vac:
        v = float(re.search(r"V_vacuo_eV\s+(-?\d+\.\d+)", open(vac).read()).group(1))
    out["V_vac_eV"] = v
    for orb, key, shift in (("HOMO", "IP_eV", "shift_occ_eV"), ("LUMO", "EA_eV", "shift_virt_eV")):
        eps, q = out[orb + "_PBE_eV"], out[key]
        ok = v is not None and eps is not None and q is not None
        out[orb + "_PBE_vac_eV"] = eps - v if ok else None
        out[shift] = -q - (eps - v) if ok else None
    json.dump(out, open(os.path.join(a.root, "levels.json"), "w"), indent=1)
    with open(os.path.join(a.root, "levels.csv"), "w") as f:
        w = csv.writer(f)
        w.writerow(out.keys())
        w.writerow(out.values())
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
