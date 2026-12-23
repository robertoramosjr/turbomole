#!/usr/bin/env python3
"""
make_rij_auxbasis.py -- assemble a Turbomole RI-J 'auxbasis' file from jbasen.

Needed when the define template writes no jbas/auxbasis (see turbomole-pipeline
gotchas).

Usage:
    python3 make_rij_auxbasis.py --elements c h n s au --basis def2-TZVP \
        --output auxbasis
"""
import argparse
import os


def data_block(lines, element, basis):
    """Return the '#...' header plus '*'-delimited data of element/basis."""
    tag = '#errors %s ' % basis
    k = next((i for i, l in enumerate(lines) if l.startswith(tag)), None)
    if k is None:
        raise SystemExit('no "%s" section for %s; add the block by hand' % (tag, element))
    start = k - 1
    while not lines[start].startswith('#'):
        start -= 1
    first = next(i for i in range(k, len(lines)) if lines[i].strip() == '*')
    last = next(i for i in range(first + 1, len(lines)) if lines[i].strip() == '*')
    return lines[start:last + 1]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--elements', nargs='+', required=True)
    ap.add_argument('--basis', default='def2-TZVP')
    ap.add_argument('--library', default=os.path.expanduser('~/software/TURBOMOLE/jbasen'))
    ap.add_argument('--output', required=True)
    a = ap.parse_args()
    out = ['*']
    for el in a.elements:
        lines = open(os.path.join(a.library, el)).read().splitlines()
        out += ['%s %s' % (el, a.basis)] + data_block(lines, el, a.basis)
    open(a.output, 'w').write('\n'.join(out) + '\n')
    print('wrote', a.output)


if __name__ == '__main__':
    main()
