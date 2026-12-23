#!/usr/bin/env python3
"""
patch_camb3lyp_au_control.py -- make a define-built control production-ready for the
CAM-B3LYP-D3(BJ)/def2-TZVP TDDFT of the azo-Au bridge clusters.

Usage:
    python3 patch_camb3lyp_au_control.py --dir <define_dir> --auxbasis <auxbasis file>

What it does (idempotent):
  * $scfiterlimit -> 1500 (house rule, TURBOMOLE skill regra 10)
  * rebuilds $atoms with a basis and jbas assignment per element
  * adds '$jbas file=auxbasis' (RI-J aux basis, copied into the dir)
  * open shell ($uhf): $scfinstab rpas -> urpa
  * keeps the $ecp / $dft / $soes / $scfinstab lines written by define
"""
import argparse
import os
import re
import shutil


def element_ranges(coord_path):
    syms = []
    with open(coord_path) as f:
        inside = False
        for line in f:
            s = line.strip()
            if s.startswith('$coord'):
                inside = True
                continue
            if s.startswith('$') and inside:
                break
            if inside and s:
                syms.append(s.split()[-1].lower())
    ranges, start = [], 1
    for i, el in enumerate(syms, 1):
        if i == len(syms) or syms[i] != el:
            ranges.append((el, start, i))
            start = i + 1
    return ranges


def atoms_block(ranges):
    lines = ['$atoms']
    for el, a, b in ranges:
        rng = f'{a}' if a == b else f'{a}-{b}'
        head = f'{el:<3}{rng}'
        extra = ''
        if el == 'au':
            body = f'   basis ={el} def2-TZVP' + ' ' * 40 + '\\\n   jbas  =' + f'{el} def2-TZVP' + ' ' * 40 + '\\\n   ecp   =au def2-ecp'
        else:
            body = f'   basis ={el} def2-TZVP' + ' ' * 40 + '\\\n   jbas  =' + f'{el} def2-TZVP'
        lines.append(head + ' ' * 40 + '\\\n' + body)
    return '\n'.join(lines) + '\n'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--dir', required=True)
    ap.add_argument('--auxbasis', required=True)
    a = ap.parse_args()
    ctl = os.path.join(a.dir, 'control')
    text = open(ctl).read()
    ranges = element_ranges(os.path.join(a.dir, 'coord'))
    text = re.sub(r'^\$atoms\n.*?(?=^\$)', atoms_block(ranges), text, count=1, flags=re.S | re.M)
    text = re.sub(r'^\$scfiterlimit\s+\d+', '$scfiterlimit       1500', text, flags=re.M)
    if re.search(r'^\$uhf\b', text, flags=re.M):
        text = re.sub(r'^\$scfinstab\s+rpas', '$scfinstab urpa', text, flags=re.M)
    if '$jbas' not in text:
        text = text.replace('$basis    file=basis', '$basis    file=basis\n$jbas    file=auxbasis', 1)
    open(ctl, 'w').write(text)
    shutil.copy(a.auxbasis, os.path.join(a.dir, 'auxbasis'))
    print('patched', a.dir, 'ranges', ranges)


if __name__ == '__main__':
    main()
