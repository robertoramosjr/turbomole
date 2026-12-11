#!/usr/bin/env python3
"""Wigner (T = 0 K, harmonic) sampling from a TURBOMOLE Cartesian Hessian.

Reads <freqdir>/{coord,hessian,vibspectrum}, checks that the Hessian reproduces
vibspectrum (all vibrational modes real), then writes P0001..PNNNN, each with
geom (sym Z x y z mass; bohr, amu) and veloc (a.u.) -- the input format of
prepare_tm_native_sh.py -- plus coord.  Point P0000 is the equilibrium geometry.

usage: wigner_sample.py <freqdir> <outdir> --npoints N --seed S
"""
import argparse
from pathlib import Path

import numpy as np

MASS = {"h": 1.008, "c": 12.011, "n": 14.007}
Z = {"h": 1, "c": 6, "n": 7}
AMU = 1822.888486      # electron masses
CM = 219474.63137      # Eh -> cm-1


def read_block(path, key):
    out, on = [], False
    for line in open(path):
        if line.startswith("$"):
            on = line.strip() == key
            continue
        if on and line.strip():
            out.append(line)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("freqdir", type=Path)
    ap.add_argument("outdir", type=Path)
    ap.add_argument("--npoints", type=int, required=True)
    ap.add_argument("--seed", type=int, required=True)
    a = ap.parse_args()

    atoms = [l.split() for l in read_block(a.freqdir / "coord", "$coord")]
    sym = [x[3].lower() for x in atoms]
    x0 = np.array([[float(v) for v in x[:3]] for x in atoms])
    n = len(sym)
    # $hessian lines: row index, line counter, up to 5 values (fixed width)
    rows = {}
    for line in read_block(a.freqdir / "hessian", "$hessian (projected)"):
        row = int(line[:3])
        rows.setdefault(row, []).extend(float(v) for v in line[5:].split())
    H = np.array([rows[i] for i in range(1, 3 * n + 1)])
    assert H.shape == (3 * n, 3 * n), H.shape
    H = (H + H.T) / 2
    m = np.repeat([MASS[s] * AMU for s in sym], 3)
    w2, L = np.linalg.eigh(H / np.sqrt(np.outer(m, m)))
    freq = np.sign(w2) * np.sqrt(np.abs(w2)) * CM

    tm = []
    for line in open(a.freqdir / "vibspectrum"):
        if line.startswith(("$", "#")):
            continue
        f = line.split()
        val = float(f[2] if len(f) > 5 else f[1])
        if val != 0.0:
            tm.append(val)
    tm = np.sort(tm)
    vib = np.argsort(np.abs(freq))[6:]
    vib = vib[np.argsort(freq[vib])]
    assert len(tm) == len(vib) == 3 * n - 6, (len(tm), len(vib))
    dev = np.abs(freq[vib] - tm).max()
    print(f"lowest 4: {np.round(freq[vib][:4], 2)}  max |ours - vibspectrum| = {dev:.2f} cm-1")
    assert dev < 1.0 and freq[vib].min() > 0, "Hessian check failed"

    w = freq[vib] / CM
    L = L[:, vib]
    rng = np.random.default_rng(a.seed)
    a.outdir.mkdir(parents=True)
    epot = []
    for p in range(a.npoints + 1):
        Q = rng.standard_normal(len(w)) * np.sqrt(0.5 / w) if p else 0 * w
        P = rng.standard_normal(len(w)) * np.sqrt(0.5 * w) if p else 0 * w
        x = x0 + (L @ Q / np.sqrt(m)).reshape(n, 3)
        v = (L @ P / np.sqrt(m)).reshape(n, 3)
        epot.append(0.5 * np.sum((w * Q) ** 2))
        d = a.outdir / f"P{p:04d}"
        d.mkdir()
        (d / "geom").write_text("".join(
            f" {s.upper():<2}{Z[s]:5.1f}{r[0]:16.8f}{r[1]:16.8f}{r[2]:16.8f}{MASS[s]:14.8f}\n" for s, r in zip(sym, x)))
        (d / "veloc").write_text("".join(f"{r[0]:18.10E}{r[1]:18.10E}{r[2]:18.10E}\n" for r in v))
        (d / "coord").write_text("$coord\n" + "".join(
            f"{r[0]:20.12f}{r[1]:20.12f}{r[2]:20.12f}  {s}\n" for s, r in zip(sym, x)) + "$end\n")
    print(f"{a.npoints} points, seed {a.seed}; <Epot> = {np.mean(epot[1:]):.5f} Eh, "
          f"expected ZPE/2 = {w.sum() / 4:.5f} Eh")


if __name__ == "__main__":
    main()
