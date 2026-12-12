#!/usr/bin/env python3
"""finalize_traj.py <T_dir> [--fail MOTIVO] : junta seg*/mdlog.1 em T_dir/mdlog.1, converte o passo do salto
(relativo ao segmento) em passo absoluto em T_dir/event.yaml e copia o jobex.out do último segmento."""
import argparse, re
from pathlib import Path

NAT = 24


def frames(path):
    L = path.read_text().split("\n")
    for i, l in enumerate(L):
        if l.startswith("t="):
            blk = L[i:i + 2 * NAT + 2]
            if len(blk) == 2 * NAT + 2 and all(len(x.split()) >= 3 for x in blk[1:1 + NAT] + blk[2 + NAT:]):
                yield float(l[2:]), blk


def finalize(T, fail=None):
    T = Path(T)
    segs = sorted(p for p in T.glob("seg[0-9][0-9]") if (p / "jobex.out").exists())
    seen, out, hop = {}, [], None
    for s in segs:
        fr = list(frames(s / "mdlog.1"))
        for t, blk in fr:
            seen[round(t, 6)] = blk
        ev = s / "event.yaml"
        if hop is None and ev.exists():
            m = re.search(r"event:\s*hop\s*\n(?:.*\n)*?\s*steps:\s*(\d+)", ev.read_text())
            if m:
                dt = float(fr[0][1][1 + NAT].split()[0])
                off, st = round(fr[0][0] / dt), int(m.group(1))
                hop = st if off and st > off else off + st  # relativo ao segmento (ou já absoluto)
    for t in sorted(seen):
        out += seen[t]
    (T / "mdlog.1").write_text("$log\n$current\n" + "\n".join(out) + "\n$end\n")
    if hop is not None:
        (T / "event.yaml").write_text(f"- event: hop\n  steps: {hop}\n")
    txt = (segs[-1] / "jobex.out").read_text() if segs else ""
    if fail:
        txt += f"\n {fail}: run_sh_traj ended abnormally\n"
    (T / "jobex.out").write_text(txt)
    return hop


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("T"); ap.add_argument("--fail")
    a = ap.parse_args()
    print("hop_step_abs=", finalize(a.T, a.fail))
