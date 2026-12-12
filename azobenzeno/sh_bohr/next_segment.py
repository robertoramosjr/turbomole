#!/usr/bin/env python3
"""next_segment.py <seg_anterior> <seg_novo> --nsteps N : continua a dinâmica S1 num diretório limpo (contorno do
limite de 255 ciclos, P00a). Herda último quadro do mdlog.1 (t absoluto), mos, sementes e amplitudes (sh_coeffs).
Parte do control.init (limpo) do segmento anterior."""
import argparse, re, shutil, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from prepare_tm_s0_continuation_v3 import last_frame  # noqa: E402

NAT = 24


def last_coeffs(d):
    """Último bloco (4 linhas) do sh_coeffs, considerando a rolagem sh_coeffslog.1, .2, ..."""
    logs = sorted(d.glob("sh_coeffslog.*"), key=lambda p: int(p.suffix[1:]))
    blocks = []
    for p in logs:
        cur = None
        for l in p.read_text().splitlines():
            if l.strip().startswith("cycle="):
                cur = []
                blocks.append((int(l.split("=")[1]), cur))
            elif l.startswith("$"):
                cur = None
            elif cur is not None and l.strip():
                cur.append(l)
    cyc, blk = max(blocks, key=lambda b: b[0])
    assert len(blk) == 4, (cyc, blk)
    return cyc, blk


def make(prev, new, nsteps):
    prev, new = Path(prev), Path(new)
    frame = last_frame(prev / "mdlog.1", NAT, 0)
    t0 = float(frame[0][2:])
    dt = float(frame[1 + NAT].split()[0])
    cyc, blk = last_coeffs(prev)
    nframes = sum(l.startswith("t=") for l in (prev / "mdlog.1").read_text().splitlines())
    assert cyc == nframes, f"sh_coeffs ciclo {cyc} != quadros {nframes}"
    new.mkdir()
    for f in ("basis", "auxbasis", "mos", "meta.json", "sh-seed-data", "sh-seed-datasaved",
              "ciss_a", "vecsao", "dipl_a"):
        shutil.copy(prev / f, new / f)
    shutil.copy(prev / "control.init", new / "control")
    shutil.copy(prev / "control.init", new / "control.init")
    (new / "coord").write_text("$coord\n" + "\n".join(frame[1:1 + NAT]) + "\n$end\n")
    (new / "mdlog.1").write_text("# AIMD log file\n$log\n$current\n" + "\n".join(frame) + "\n$end\n")
    (new / "sh_coeffslog.1").write_text("$sh_coeffs\n cycle=     1\n" + "\n".join(blk) + "\n$end\n")
    m = (prev / "mdmaster").read_text()
    m, n1 = re.subn(r"^\$nsteps.*$", f"$nsteps      {nsteps}", m, flags=re.M)
    m, n2 = re.subn(r"^\$md_status\n(?:[^$\n].*\n)+", f"$md_status\n  free\n  from t= {t0 - dt:.10f}       until t=  {t0:.10f}\n", m, flags=re.M)
    m, n3 = re.subn(r"^(\$md_action\n\s*fix total energy\n\s*from t=).*$", rf"\g<1> {t0:.10f}", m, flags=re.M)
    m, n4 = re.subn(r"^\s*\d+(\s+mdlog\.1)\s*$", r"       0\1", m, flags=re.M)
    assert re.search(r"^\$tsteps\s+\d+", m, flags=re.M), "mdmaster sem $tsteps: o frog reiniciaria as amplitudes"
    assert (n1, n2, n3, n4) == (1, 1, 1, 1), (n1, n2, n3, n4)
    (new / "mdmaster").write_text(m)
    return t0, cyc


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("prev"); ap.add_argument("new"); ap.add_argument("--nsteps", type=int, required=True)
    a = ap.parse_args()
    t0, cyc = make(a.prev, a.new, a.nsteps)
    print(f"ok {a.new} t0={t0 / 41.341373:.2f} fs (coeffs do ciclo {cyc})")
