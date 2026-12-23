#!/usr/bin/env python3
"""Build T6-aguas input with 1 H2O accepting an H bond from the attacking OH (O21-H22...Ow).

Usage: build_t6_o21.py SRC_DIR DST_DIR   (SRC_DIR = t6_aguas_1h2o, run 1520)
"""
import argparse, math, os, shutil

ANG = 1.8897259886
ap = argparse.ArgumentParser()
ap.add_argument('src'); ap.add_argument('dst')
a = ap.parse_args()
# TS without water: converged T5 geometry (first 22 atoms)
rows = [l.split() for l in open(os.path.join(a.src, '..', 't5_ts_2.2500', 'coord'))]
rows = [r for r in rows if len(r) == 4]
assert len(rows) == 22 and rows[20][3] == 'o' and rows[21][3] == 'h'
X = [[float(v) for v in r[:3]] for r in rows]
O, H = X[20], X[21]
assert 0.90 < math.dist(O, H) / ANG < 1.05
u = [(H[i]-O[i]) / math.dist(O, H) for i in range(3)]
best = None
# O_w on the O-H axis (1.85 A from H); scan the water plane for the largest clearance
def nrm(v): n = math.sqrt(sum(x*x for x in v)); return [x/n for x in v]
def heavy(P): return min(math.dist(P, x)/ANG for j, x in enumerate(X) if rows[j][3] != 'h' and j != 20)
# smallest tilt off the O-H axis giving O_w at >= 2.80 A from every ring heavy atom
cands = []
for k in range(4000):
    z = 1 - 2*(k+0.5)/4000; ph = k*math.pi*(3-math.sqrt(5)); r = math.sqrt(1-z*z)
    v = [r*math.cos(ph), r*math.sin(ph), z]
    ang = math.degrees(math.acos(max(-1, min(1, sum(v[i]*u[i] for i in range(3))))))
    P = [H[i] + 1.85*ANG*v[i] for i in range(3)]
    if ang <= 50 and heavy(P) >= 2.80 and all(math.dist(P, x)/ANG >= 2.2 for j, x in enumerate(X) if j != 21):
        cands.append((ang, v, P))
assert cands, 'no clash-free water position'
tilt, u, Ow = min(cands)
print('tilt off O-H axis (deg) %.1f, O_w-heavy %.2f A' % (tilt, heavy(Ow)))
t = [1, 0, 0] if abs(u[0]) < 0.9 else [0, 1, 0]
def norm(v): n = math.sqrt(sum(x*x for x in v)); return [x/n for x in v]
p = norm([u[1]*t[2]-u[2]*t[1], u[2]*t[0]-u[0]*t[2], u[0]*t[1]-u[1]*t[0]])
q = [u[1]*p[2]-u[2]*p[1], u[2]*p[0]-u[0]*p[2], u[0]*p[1]-u[1]*p[0]]
half = math.radians(104.52/2)
for k in range(360):
    f = math.radians(k)
    s = [math.cos(f)*p[i] + math.sin(f)*q[i] for i in range(3)]
    hs = [[Ow[i] + 0.9572*ANG*(math.cos(half)*u[i] + sg*math.sin(half)*s[i]) for i in range(3)] for sg in (1, -1)]
    m = min(math.dist(h, x) for h in hs for x in X)
    if best is None or m > best[0]:
        best = (m, hs)
d = sorted((math.dist(Ow, x)/ANG, j+1, rows[j][3]) for j, x in enumerate(X) if j != 21)
print('clearance H_w %.2f A; O_w contacts' % (best[0]/ANG), [(round(r, 2), j, e) for r, j, e in d[:4]])
assert best[0]/ANG > 1.8 and all(r > (2.1 if e == 'h' else 2.75) for r, j, e in d)
os.makedirs(a.dst)
with open(os.path.join(a.dst, 'coord'), 'w') as fh:
    fh.write('$coord\n')
    for x, e in zip(X + [Ow] + best[1], [r[3] for r in rows] + ['o', 'h', 'h']):
        fh.write('    %.14f  %.14f  %.14f  %s\n' % (*x, e))
    fh.write('$end\n')
for n in ('basis', 'auxbasis', 'alpha', 'beta'):
    shutil.copy(os.path.join(a.src, '_define_tmp', n), os.path.join(a.dst, n))
drop = ('$dipgrad', '$hessian', '$vibrational', '$dipole', '$ssquare', '$charge', '$last', '$grad',
        '$optinfo', '$hessapprox', '$subenergy', '$pop')
keep, skip = [], False
for l in open(os.path.join(a.src, 'control')):
    if l.startswith('$'):
        skip = l.startswith(drop)
    if not skip:
        keep.append(l)
open(os.path.join(a.dst, 'control'), 'w').writelines(keep)
job = open(os.path.join(a.src, 'job_t6.sh')).read()
job = job.replace('t6_aguas_1h2o', 't6_aguas_o21').replace('H2O explicita', 'H2O no O21')
open(os.path.join(a.dst, 'job_t6.sh'), 'w').write(job)
