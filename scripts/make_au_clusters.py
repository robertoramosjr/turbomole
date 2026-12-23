#!/usr/bin/env python3
"""
make_au_clusters.py -- cut nested Au_n-molecule clusters from a periodic junction.

Keeps every non-Au atom plus the N Au atoms closest to the molecule (minimum
image in x,y only), unwrapped around the first molecule atom. Writes au<N>.xyz.

Usage:
    python3 make_au_clusters.py --xyz bridge_FINAL.xyz --cell-xy 22.0 \
        --n 2 6 12 --output-dir clusters
"""
import argparse
import math
import os


def read_xyz(path):
    lines = open(path).read().splitlines()
    atoms = []
    for line in lines[2:2 + int(lines[0])]:
        p = line.split()
        atoms.append((p[0], [float(v) for v in p[1:4]]))
    return atoms


def distance(a, b, length):
    d = [a[1][i] - b[1][i] for i in range(3)]
    for i in (0, 1):
        d[i] -= length * round(d[i] / length)
    return math.sqrt(sum(v * v for v in d))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--xyz', required=True)
    ap.add_argument('--cell-xy', type=float, required=True, help='square cell side in x,y (Angstrom)')
    ap.add_argument('--n', type=int, nargs='+', required=True, help='numbers of Au atoms')
    ap.add_argument('--output-dir', required=True)
    a = ap.parse_args()

    atoms = read_xyz(a.xyz)
    mol = [x for x in atoms if x[0] != 'Au']
    au = sorted((x for x in atoms if x[0] == 'Au'),
                key=lambda x: min(distance(x, m, a.cell_xy) for m in mol))
    os.makedirs(a.output_dir, exist_ok=True)
    ref = mol[0][1]
    for n in a.n:
        sel = mol + au[:n]
        with open(os.path.join(a.output_dir, 'au%d.xyz' % n), 'w') as f:
            f.write('%d\nau%d\n' % (len(sel), n))
            for sym, c in sel:
                x, y = (c[i] - a.cell_xy * round((c[i] - ref[i]) / a.cell_xy) for i in (0, 1))
                f.write('%s %.6f %.6f %.6f\n' % (sym, x, y, c[2]))
        print('au%d: %d atoms' % (n, len(sel)))


if __name__ == '__main__':
    main()
