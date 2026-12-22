#!/usr/bin/env python3
"""Build neutral/cation/anion CAM-B3LYP-D3(BJ) single points (vertical Delta-SCF).

Usage: setup_dscf_ip_ea.py --xyz mol.xyz --output-dir DIR [--basis def2-TZVP]
Needs pexpect and `define` in PATH.
"""
import argparse, os, re, subprocess, time
import pexpect

STATES = {"neutro": 0, "cation": 1, "anion": -1}
DROP = ("scfiterlimit", "scfconv", "denconv", "ricore", "rij", "senex", "disp3")
ADD = "$scfiterlimit 1500\n$scfconv 7\n$denconv 1d-7\n$ricore 4000\n$rij\n$senex\n$disp3 bj\n"


def run_define(workdir, charge, basis):
    child = pexpect.spawn("define", cwd=workdir, timeout=30, encoding="utf-8")
    with open(os.path.join(workdir, "define_session.log"), "w") as log:
        child.logfile = log
        def send(s, wait=1.0):
            child.sendline(s)
            time.sleep(wait)
        for s in ("", "", "a coord", "*", "no"):
            send(s)
        send("b all " + basis, 2.0)
        send("*")
        for s in ("eht", "", str(charge), ""):
            send(s)
        if charge != 0:  # open shell asks about natural orbitals
            send("n")
        for s in ("dft", "func cam-b3lyp", "grid m4", "on", "", "ri", "on", "m 4000", ""):
            send(s)
        send("*", 2.0)
        send("*", 2.0)
        child.expect(pexpect.EOF, timeout=60)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--xyz", required=True)
    ap.add_argument("--output-dir", required=True)
    ap.add_argument("--basis", default="def2-TZVP")
    a = ap.parse_args()
    here = os.path.dirname(os.path.abspath(__file__))
    for name, charge in STATES.items():
        d = os.path.join(a.output_dir, name)
        os.makedirs(d)
        subprocess.run(["python3", os.path.join(here, "scripts", "xyz_to_coord.py"), "--xyz", a.xyz,
                        "--output", os.path.join(d, "coord")], check=True)
        run_define(d, charge, a.basis)
        path = os.path.join(d, "control")
        text = open(path).read()
        for key in DROP:
            text = re.sub(r"^\$%s\b.*\n(?:[ \t].*\n)*" % key, "", text, flags=re.M)
        text = text.replace("$end", ADD + "$end", 1)
        open(path, "w").write(text)
        assert "cam-b3lyp" in text, "functional missing in " + path
        assert "$jbas" in text, "auxbasis missing in " + path
        assert ("$uhf" in text) == (charge != 0), "unexpected spin setup in " + path
        print(name, "ok")


if __name__ == "__main__":
    main()
