#!/usr/bin/env python3
"""Animação de trajetórias SH (S1 -> S0) do azobenzeno: molécula 3D + diedro CNNC no tempo.
Uso: ~/miniforge3/envs/figs/bin/python make_movie.py   (gera azo_sh_cis.mp4 e .gif nesta pasta)"""
import json, os, sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
matplotlib.rcParams['animation.ffmpeg_path'] = os.path.join(os.path.dirname(sys.executable), 'ffmpeg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.animation import FuncAnimation, FFMpegWriter, PillowWriter
sys.path.insert(0, os.path.expanduser('~/work_turbomole/scripts'))
from classify_tm_md import dihedral
from summarize_sh_traj import summarize

HERE = os.path.expanduser('~/work_turbomole/azobenzeno/sh_bohr/video')
CIS = os.path.join(HERE, '..', 'cis420')
TRAJ = [('P0199', 'cis → trans'), ('P0010', 'cis → cis')]
BOHR, FS = 0.529177, 41.341373
COL = {'c': '#4a4a4a', 'n': '#2b5fd9', 'h': '#d9d9d9'}
SIZE = {'c': 150, 'n': 190, 'h': 60}
S1C, S0C = '#d1495b', '#2a9d8f'

def frames(path):
    L = open(path).read().split('\n'); out = {}
    for i, l in enumerate(L):
        if l.startswith('t=') and i + 24 < len(L):
            rows = [L[i + 1 + k].split() for k in range(24)]
            out[round(float(l[2:]) / FS, 2)] = (np.array([[float(x) for x in r[:3]] for r in rows]) * BOHR,
                                                [r[3] for r in rows])
    return out

def kabsch(x, ref, w):
    a, b = x[w] - x[w].mean(0), ref[w] - ref[w].mean(0)
    u, _, vt = np.linalg.svd(a.T @ b)
    d = np.diag([1, 1, np.sign(np.linalg.det(u @ vt))])
    return (x - x[w].mean(0)) @ (u @ d @ vt)

def load(name):
    d = os.path.join(CIS, name)
    mj = d + '/meta.json'
    cnnc = json.load(open(mj))['cnnc'] if os.path.exists(mj) else [0, 22, 23, 6]  # padrão do cis
    f = frames(d + '/seg01/mdlog.1')
    t0 = min(frames(d + '/s0/mdlog.1'))
    f = {t: v for t, v in f.items() if t < t0}
    f.update(frames(d + '/s0/mdlog.1'))
    t = np.array(sorted(f)); el = f[t[0]][1]
    heavy = np.array([e != 'h' for e in el])
    x0 = f[t[0]][0]; x0 = x0 - x0[heavy].mean(0)
    axes = np.linalg.svd(x0[heavy])[2]                       # eixos principais da geometria inicial
    a = np.radians(25); rx = np.array([[1, 0, 0], [0, np.cos(a), -np.sin(a)], [0, np.sin(a), np.cos(a)]])
    ref = x0 @ axes.T @ rx.T
    if np.linalg.det(axes) < 0: axes[2] *= -1; ref = x0 @ axes.T @ rx.T
    X = []
    for ti in t:
        ref = kabsch(f[ti][0], ref, heavy); X.append(ref)
    dmax = {'cc': 1.65, 'cn': 1.65, 'nn': 1.45, 'ch': 1.25, 'hn': 1.2}
    bonds = [(i, j) for i in range(24) for j in range(i + 1, 24)
             if np.linalg.norm(x0[i] - x0[j]) < dmax.get(''.join(sorted(el[i] + el[j])), 0)]
    return dict(t=t, X=np.array(X), el=el, bonds=bonds, cnnc=cnnc,
                phi=np.array([abs(dihedral(x[cnnc])) for x in X]),
                hop=summarize(d)['t_hop_fs'])

data = [load(n) for n, _ in TRAJ]
times = np.arange(0, int(min(d['t'][-1] for d in data)) + 1, 1.0)

fig = plt.figure(figsize=(12.8, 7.2), dpi=100)
gs = fig.add_gridspec(2, 2, height_ratios=[2.3, 1], hspace=0.05, wspace=0.05, left=0.07, right=0.98, top=0.90, bottom=0.09)
mol = [fig.add_subplot(gs[0, i]) for i in range(2)]
ax = fig.add_subplot(gs[1, :])
fig.suptitle('Azobenzeno cis, 420 nm: surface hopping CAM-B3LYP-D3(BJ)/def2-SVP (TDA), fase gás', fontsize=15)
lim = max(np.abs(d['X'][:, :, 0]).max() for d in data) + 0.5
ylim = max(np.abs(d['X'][:, :, 1]).max() for d in data) + 0.5

def draw(k):
    tn = times[min(k, len(times) - 1)]
    ax.clear()
    ax.axhline(90, color='#bbb', lw=0.8, ls=':')
    for (name, lab), d, m, style in zip(TRAJ, data, mol, ['-', '--']):
        i = int(np.argmin(np.abs(d['t'] - tn))); x = d['X'][i]; s1 = tn < d['hop']
        m.clear(); m.set_xlim(-lim, lim); m.set_ylim(-ylim, ylim); m.set_aspect('equal'); m.axis('off')
        for bi, bj in sorted(d['bonds'], key=lambda b: x[b[0], 2] + x[b[1], 2]):
            z = 10 + (x[bi, 2] + x[bj, 2]) / 2; mid = (x[bi, :2] + x[bj, :2]) / 2
            m.add_collection(LineCollection([[x[bi, :2], mid], [mid, x[bj, :2]]], linewidths=5,
                                            colors=[COL[d['el'][bi]], COL[d['el'][bj]]], zorder=z))
        for a in range(24):
            e = d['el'][a]
            m.scatter(*x[a, :2], s=SIZE[e], c=COL[e], edgecolors='black', linewidths=0.6, zorder=10 + x[a, 2] + 0.05)
        m.set_title(f'{lab}   (trajetória {name})', fontsize=13)
        m.text(0.5, 0.02, 'estado S₁ (excitado)' if s1 else 'estado S₀ (fundamental)', transform=m.transAxes,
               ha='center', fontsize=14, color='white', bbox=dict(boxstyle='round', fc=S1C if s1 else S0C, ec='none'))
        sel = d['t'] <= tn
        ax.plot(d['t'], d['phi'], style, color='#ddd', lw=1)
        ax.plot(d['t'][sel], d['phi'][sel], style, color='black', lw=1.8, label=lab)
        ax.plot(d['t'][i], d['phi'][i], 'o', ms=9, color=S1C if s1 else S0C)
        ax.axvline(d['hop'], color='#888', lw=1, ls=style)
        ax.text(d['hop'] + 0.7, 8, 'salto', fontsize=9, color='#555', rotation=90)
    ax.set_xlim(0, times[-1]); ax.set_ylim(0, 185); ax.set_yticks([0, 90, 180])
    ax.set_xlabel('tempo (fs)', fontsize=12); ax.set_ylabel('|diedro CNNC| (°)', fontsize=12)
    ax.text(1.0, 1.04, f't = {tn:5.0f} fs', transform=ax.transAxes, ha='right', fontsize=13, family='monospace')
    ax.legend(loc='upper left', fontsize=10, frameon=False)

n = len(times) + 30                                           # 2 s parados no fim
if len(sys.argv) > 1:
    for k in map(int, sys.argv[1:]):
        draw(k); fig.savefig(f'{HERE}/check_{k}.png')
else:
    an = FuncAnimation(fig, draw, frames=n)
    an.save(f'{HERE}/azo_sh_cis.mp4', writer=FFMpegWriter(fps=15, codec='libx264', extra_args=['-pix_fmt', 'yuv420p', '-crf', '20']))
    an.save(f'{HERE}/azo_sh_cis.gif', writer=PillowWriter(fps=15), dpi=70)
