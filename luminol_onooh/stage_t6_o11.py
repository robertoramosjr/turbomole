# Monta a entrada T6-aguas: TS C6-O (t5_ts_2.2500) + 1 H2O explicita ligada por H ao O11.
import math, sys, os
SRC, DST = sys.argv[1], sys.argv[2]
ANG = 1.8897259886
rows = []
for l in open(os.path.join(SRC, 'coord')):
    p = l.split()
    if len(p) == 4:
        rows.append(([float(p[0]), float(p[1]), float(p[2])], p[3]))
at = [r[0] for r in rows]; el = [r[1] for r in rows]
ALIGN = 1  # indice 1-based do O aceptor (O11 no arquivo)
O = at[10]; assert el[10] == 'o', el[10]
C = at[0]
def sub(a, b): return [a[i]-b[i] for i in range(3)]
def add(a, b, s=1.0): return [a[i]+s*b[i] for i in range(3)]
def norm(a): n = math.sqrt(sum(x*x for x in a)); return [x/n for x in a]
def dist(a, b): return math.dist(a, b)
def cross(a, b): return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
best = None
N = 2000
for k in range(N):
    z = 1 - 2*(k+0.5)/N
    phi = k*math.pi*(3-math.sqrt(5))
    r = math.sqrt(1-z*z)
    u = [r*math.cos(phi), r*math.sin(phi), z]   # direcao O11 -> O_w
    Ow = add(O, u, 2.9*ANG)
    d1 = [-x for x in u]                         # H1 aponta para O11
    H1 = add(Ow, d1, 0.9572*ANG)
    # perpendicular
    t = [1.0, 0.0, 0.0] if abs(u[0]) < 0.9 else [0.0, 1.0, 0.0]
    p = norm(cross(u, t))
    th = math.radians(104.52)
    d2 = [math.cos(th)*d1[i] + math.sin(th)*p[i] for i in range(3)]
    H2 = add(Ow, d2, 0.9572*ANG)
    new = [Ow, H1, H2]
    m = 1e9
    for j, a in enumerate(at):
        if j == 10:
            # O11: so checa O_w e H2 (H1 e a ligacao de H-bond, 1.9 A)
            for q in (Ow, H2):
                m = min(m, dist(q, a))
            continue
        for q in new:
            m = min(m, dist(q, a))
    if best is None or m > best[0]:
        best = (m, new)
m, new = best
print('clearance_min_bohr', round(m, 3), 'Ang', round(m/ANG, 3))
print('H1-O11 (A):', round(dist(new[1], O)/ANG, 3), ' O_w-O11 (A):', round(dist(new[0], O)/ANG, 3))
assert m/ANG > 1.6, 'folga pequena demais'
os.makedirs(DST, exist_ok=True)
with open(os.path.join(DST, 'coord'), 'w') as f:
    f.write('$coord\n')
    for (x, e) in zip(at, el):
        f.write('    %.14f  %.14f  %.14f  %s\n' % (x[0], x[1], x[2], e))
    for q, e in zip(new, ['o', 'h', 'h']):
        f.write('    %.14f  %.14f  %.14f  %s\n' % (q[0], q[1], q[2], e))
    f.write('$end\n')
for n in ('control', 'basis', 'auxbasis'):
    open(os.path.join(DST, n), 'w').write(open(os.path.join(SRC, n)).read())
print('ok', len(at)+3, 'atomos')
