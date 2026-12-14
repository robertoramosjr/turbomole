#!/usr/bin/env python3
"""Lote SH cis: status, tempos de salto, s/passo e deriva de Etot. Uso: ~/miniforge3/envs/figs/bin/python analyze_sh_energy.py"""
import glob,os,re,sys,collections
import numpy as np
sys.path.insert(0,os.path.expanduser('~/work_turbomole/scripts'))
from summarize_sh_traj import summarize
B=os.path.expanduser('~/work_turbomole/azobenzeno/sh_bohr/cis420')
M={'c':12.011,'h':1.008,'n':14.007}; EV=27.211386
def ekin(p):
    L=open(p).read().split('\n'); out=[]
    for i,l in enumerate(L):
        if l.startswith('t=') and i+49<len(L):
            try:
                v=[L[i+26+k].split() for k in range(24)]
                out.append(sum(0.5*M[L[i+1+k].split()[3]]*1822.888486*sum(float(x.replace('D','E'))**2 for x in v[k][1:4]) for k in range(24)))
            except (ValueError,IndexError,KeyError): pass
    return np.array(out)
def epot(p):
    r={}
    for l in open(p):
        s=l.split()
        if s and s[0].isdigit(): r[int(s[0])]=float(s[1].replace('D','E'))+(float(s[4].replace('D','E')) if len(s)>4 else 0)
    return np.array([r[k] for k in sorted(r)])
def etot(d):
    a,b=ekin(d+'/mdlog.1'),epot(d+'/energy'); n=min(len(a),len(b))
    return (a[:n]+b[:n])*EV
rows=[];ex=[]
for d in sorted(glob.glob(B+'/P[0-9]*')):
    if not os.path.isdir(d): continue
    if '.' in os.path.basename(d): continue
    r=summarize(d)
    ri=open(d+'/run_info.txt').read()
    s1=[(float(w)/(int(f)-1)) for _,f,w in re.findall(r'(seg\d+) rc=\d+ frames=(\d+) wall=(\d+)s',ri)]
    s0=[float(w)/(int(f)-1) for f,w in re.findall(r' s0 K=\d+ \S+ rc=\d+ frames=(\d+) wall=(\d+)s',ri)]
    r['s1']=s1[-1] if s1 else None; r['s0']=s0[-1] if s0 else None
    r['segs']=len(glob.glob(d+'/seg*'))
    r['prof']=(re.findall(r's0 K=(\d+ \S+) rc',ri) or ['-'])[-1]
    E1=etot(d+'/seg01'); r['d1']=E1-E1[0]
    if os.path.exists(d+'/s0/energy'):
        E0=etot(d+'/s0'); r['d0']=E0-E0[0]; r['j']=E0[0]-E1[min(int(r['t_hop_fs']*2) if r['t_hop_fs'] else 0,len(E1)-1)]
    rows.append(r)
print('N',len(rows),collections.Counter(r['status'] for r in rows),collections.Counter(r['product'] for r in rows))
print('prof',collections.Counter(r['prof'] for r in rows),'segs',collections.Counter(r['segs'] for r in rows))
def st(n,x): x=np.array(x,float); print(f'{n}: n={len(x)} mediana={np.median(x):.3f} min={x.min():.3f} max={x.max():.3f}')
st('t_hop_fs',[r['t_hop_fs'] for r in rows if r['t_hop_fs']]); st('cnnc_hop',[abs(r['cnnc_hop']) for r in rows if r['cnnc_hop'] is not None])
st('s/passo S1',[r['s1'] for r in rows if r['s1']]); st('s/passo S0',[r['s0'] for r in rows if r['s0']])
st('max|dE| S1 (eV)',[np.abs(r['d1']).max() for r in rows]); st('dE final S1',[r['d1'][-1] for r in rows])
st('max|dE| S0 (eV)',[np.abs(r['d0']).max() for r in rows if 'd0' in r]); st('dE final S0',[r['d0'][-1] for r in rows if 'd0' in r])
st('salto Etot S0-S1',[r['j'] for r in rows if 'j' in r])
for r in rows:
    big=np.abs(r['d1']).max()>0.3 or ('d0' in r and np.abs(r['d0']).max()>0.3)
    if r['status']!='hop_ok' or r['product']=='trans' or big:
        print(r['traj'],r['status'],r['product'],'thop',r['t_hop_fs'],'cnnc10',r['cnnc_mean_last10'],'dE1 %.2f'%np.abs(r['d1']).max(),'dE0 %.2f'%np.abs(r.get('d0',[0])).max())
