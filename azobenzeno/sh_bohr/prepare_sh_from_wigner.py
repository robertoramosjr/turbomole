#!/usr/bin/env python3
"""Monta uma trajetória de SH nativo do TM (CAM-B3LYP/SVP-TDA) a partir de um ponto Wigner P####.
Uso: prepare_sh_from_wigner.py <P_dir> <dest> --iso cis|trans [--nsteps N] [--gap 0.2] [--senex none|dsenex]
                             [--maxcor MiB_por_core] [--md-action fix|free] [--seed S] [--maxlog 1000]
Adaptado de scripts/prepare_tm_native_sh.py (que não é alterado). dt=0,5 fs. veloc em t=0 (erro O(dt/2) aceito).
Seed distinta por trajetória: offset(iso)+int(P####) (outubro usou 179 em todas)."""
import argparse, json, re, shutil, subprocess, sys
from pathlib import Path
FS = 41.341373
ap = argparse.ArgumentParser()
ap.add_argument("pdir"); ap.add_argument("dest"); ap.add_argument("--iso", required=True, choices=["cis", "trans"])
ap.add_argument("--nsteps", type=int, default=200); ap.add_argument("--gap", type=float, default=0.2)
ap.add_argument("--dt-fs", type=float, default=0.5); ap.add_argument("--senex", default="dsenex", choices=["none", "dsenex"])
ap.add_argument("--maxcor", type=int, default=1500); ap.add_argument("--md-action", default="fix", choices=["fix", "free"])
ap.add_argument("--seed", type=int, default=None); ap.add_argument("--maxlog", type=int, default=1000)
a = ap.parse_args()
src, dst = Path(a.pdir), Path(a.dest); dst.mkdir(parents=True, exist_ok=True)
pnum = int(src.name.lstrip("P"))
seed = a.seed if a.seed is not None else {"cis": 100000, "trans": 200000}[a.iso] + pnum
geom = [l.split() for l in (src / "geom").read_text().splitlines() if l.strip()]
vel = [l.split() for l in (src / "veloc").read_text().splitlines() if l.strip()]
assert len(geom) == len(vel) == 24, (len(geom), len(vel))
dt = a.dt_fs * FS
for f in ("basis", "auxbasis", "mos"): shutil.copy(src / f, dst / f)
(dst / "coord").write_text("$coord\n" + "".join(f"{float(g[2]):20.12f}{float(g[3]):20.12f}{float(g[4]):20.12f}     {g[0].lower()}\n" for g in geom) + "$end\n")

# control: a partir do P####/control, sem blocos de resultado/estado; mantém base, DFT, rij, disp3, scf*
DROP = r"^\$(last|subenergy|orbital_max_rnorm|charge from|dipole from|actual|soes|scfinstab|rpacor|denconv|xctype|end|scfiterlimit|scfdamp|scforbitalshift|scfconv|ricore|maxcor|senex|dsenex|dft|energy|grad|nacme|excitation|currentstate|active|surface_hopping|exopt|rpaconv)\b"
out, skip = [], False
for l in (src / "control").read_text().splitlines():
    if re.match(DROP, l):
        skip = True; continue
    if l.startswith("$"): skip = False
    if skip and l.startswith((" ", "\t")): continue   # corpo indentado do bloco removido
    if skip and re.match(r"^\s*(x\s|\|)", l): continue
    skip = False
    if re.match(r"^\s*(functional|gridsize|weight)\b", l): continue
    out.append(l)
ctrl = "\n".join(out) + "\n"
ctrl += f"""$scfiterlimit 300
$scfdamp   start=0.300  step=0.050  min=0.100
$scforbitalshift  automatic=.1
$scfconv   7
$ricore     {a.maxcor}
$maxcor     {a.maxcor} MiB  per_core
$dft
   functional cam-b3lyp
   gridsize   m4
   weight derivatives
$senex
""" if a.senex == "dsenex" else f"""$scfiterlimit 300
$scfdamp   start=0.300  step=0.050  min=0.100
$scforbitalshift  automatic=.1
$scfconv   7
$ricore     {a.maxcor}
$maxcor     {a.maxcor} MiB  per_core
$dft
   functional cam-b3lyp
   gridsize   m4
   weight derivatives
"""
if a.senex == "dsenex": ctrl += "$dsenex\n"
ctrl += """$scfinstab ciss
$soes
 a 1
$exopt all
$rpacor 4000
$rpaconv 8
$nacme
$grad file=gradient
$exgradient1 file=grad1
$nacvector01 file=nacv01
$excitation
$currentstate 1
$active
 cycle= 1
   1
$surface_hopping
$energy file=energy
$end
"""
(dst / "control").write_text(ctrl)
sd = subprocess.run([sys.executable, str(Path(__file__).resolve().parents[2] / "seed_sh_log_groups.py"), str(dst / "control"), "--maxlog", str(a.maxlog)])
assert sd.returncode == 0
act = "$md_action\n  fix total energy\n  from t= 0.00000000000\n" if a.md_action == "fix" else "$md_action\n"
(dst / "mdmaster").write_text(f"""# A I M D : master file (native TM SH, Bohr)
$nsteps      {a.nsteps}
$natoms        {len(geom)}
$surface_hopping
$gap_threshold {a.gap}
$log file=mdlog.1
$current file=mdlog.1
$turbomole file=control
$seed                        {seed}
$title
$log_history
  maxlog      {a.maxlog}
       0                    mdlog.1
$ke_control
  length     50
  response      1
$barrier
$constraints
  algorithm   none
  tolerance  0.1000000E-01
  corpercyc  0.2500000
$md_status
  free
  from t= {-dt:.10f}       until t=  0.00000000000
{act}$sh_seed                              {seed}
$au_seed                              {seed}
$end
""")
L = ["# AIMD log file", "$log", "$current", "t=   0.000000000"]
L += [f"{float(g[2]):20.12f}{float(g[3]):20.12f}{float(g[4]):20.12f}     {g[0].lower()}" for g in geom]
L.append(f"  {dt:.10f}       0.00000000000")
L += [f"{g[0].lower():<2}{float(v[0]):22.12E}{float(v[1]):22.12E}{float(v[2]):22.12E}" for g, v in zip(geom, vel)]
L.append("$end")
(dst / "mdlog.1").write_text("\n".join(L) + "\n")
(dst / "meta.json").write_text(json.dumps({"point": src.name, "iso": a.iso, "seed": seed, "senex": a.senex, "gap": a.gap,
    "md_action": a.md_action, "cnnc": [0, 22, 23, 6] if a.iso == "cis" else [4, 22, 23, 7], "t_fs": 0.0}))
print(f"ok {dst} {src.name} seed={seed} senex={a.senex} nsteps={a.nsteps}")
