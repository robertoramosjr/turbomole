#!/usr/bin/env python3
"""dG‡ of the C6-O TS with/without explicit water (1 M solutes, 55.34 M water, qRRHO).

Usage: barrier_t6.py ROOT OUT.csv   (ROOT = luminol_onooh)
Runs freeh (scale 1.0) in a copy <ts_dir>/thermo_freeh; reuses reaction_free_energy.py.
"""
import argparse, csv, os, shutil, subprocess, sys
sys.path.insert(0, os.path.expanduser('~/work_turbomole/scripts'))
import reaction_free_energy as rfe
ap = argparse.ArgumentParser(); ap.add_argument('root'); ap.add_argument('out'); a = ap.parse_args()
ts = {'ts': '_ts_c6/t5_ts_2.2500', 'ts_w_o11': '_ts_c6/t6_aguas_1h2o'}
for d in ts.values():
    src = os.path.join(a.root, d); t = os.path.join(src, 'thermo_freeh')
    assert os.path.exists(os.path.join(src, 'converged'))
    if not os.path.exists(os.path.join(t, 'freeh.out')):
        os.makedirs(t, exist_ok=True)
        for f in 'control coord energy vibspectrum basis auxbasis alpha beta'.split():
            shutil.copy(os.path.join(src, f), t)
        with open(os.path.join(t, 'freeh.out'), 'w') as o, open(os.path.join(t, 'freeh.err'), 'w') as e:
            subprocess.run(['freeh'], input='\n1.0\n\nq\n', text=True, cwd=t, stdout=o, stderr=e)
sub = '/opt-cosmo_def2-TZVP_m06-2x'
dirs = dict(ts, lh2='lh2_n2n3' + sub, oh='oh_rad' + sub, h2o='h2o' + sub)
G = {}
for n, d in dirs.items():
    G[n] = rfe.read_species_G({'name': n, 'dir': d, 'sigma': '2' if n == 'h2o' else '1'}, a.root, None)
rows = [('TS_sem_agua', 'LH2+OH', G['ts'] - G['lh2'] - G['oh']),
        ('TS_H2O_no_O11', 'LH2+OH+H2O', G['ts_w_o11'] - G['lh2'] - G['oh'] - G['h2o'])]
rows.append(('ddG_O11', 'com - sem', rows[1][2] - rows[0][2]))
with open(a.out, 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['label', 'ref', 'dG_kcal'])
    w.writerows([(l, r, '%.2f' % v) for l, r, v in rows])
print(open(a.out).read())
