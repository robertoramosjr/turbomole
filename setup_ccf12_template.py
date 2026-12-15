#!/usr/bin/env python3
"""
setup_ccf12_template.py

Build a CCSD(F12*)(T)/cc-pVTZ-F12 single-point directory (gas phase) for the
ccsdf12 module: dscf, then ccsdf12. define is driven with pexpect (orbital,
CBAS, CABS and JKBAS all cc-pVTZ-F12, default frozen core, slater 1.0 as
recommended in manual 8.0 ch. 11). The electron count is checked against the
requested charge; open shells come out as UHF.

Usage:
    python3 setup_ccf12_template.py --coord coord --charge -1 --output-dir d
"""

import argparse
import os
import re
import shutil
import sys

from setup_reaction_template import _drop_group, check_electrons

BASIS = "cc-pVTZ-F12"


def patch_cc_control(text, maxcor_mib):
    """SCF limits/thresholds required before ccsdf12 (manual 8.0 ch. 11)."""
    for key in ("scfiterlimit", "scfconv", "denconv", "maxcor"):
        text = _drop_group(text, key)
    extra = ("$scfiterlimit 1500\n$scfconv 9\n$denconv 1d-7\n"
             f"$maxcor {maxcor_mib} MiB per_core\n")
    return re.sub(r"^\$end", lambda m: extra + "$end", text, count=1, flags=re.MULTILINE)


def run_define(work_dir, charge, maxcor_mib, log_path):
    import pexpect
    child = pexpect.spawn("define", cwd=work_dir, timeout=20, encoding="utf-8",
                          codec_errors="replace")
    with open(log_path, "w") as log:
        def send(line, quiet=2.0):
            log.write(f"\n>>>>> {line!r}\n")
            child.sendline(line)
            chunks = []
            while True:
                try:
                    chunks.append(child.read_nonblocking(100000, quiet))
                except (pexpect.TIMEOUT, pexpect.EOF):
                    break
            text = "".join(chunks)
            log.write(text)
            return text

        for line in ("", "", "a coord", "*", "no", f"b all {BASIS}", "*",
                     "eht", "y", str(charge)):
            out = send(line)
        # open shells ask more occupation questions than closed shells: accept
        # the defaults until the GENERAL MENU shows up
        for answer in ("y", "", "", ""):
            if "GENERAL MENU" in out:
                break
            out = send(answer)
        if "GENERAL MENU" not in out:
            raise RuntimeError(f"define: no GENERAL MENU -- check {log_path}")
        for line in ("cc", "freeze", "*", "cbas", f"b all {BASIS}", "*",
                     "memory", str(maxcor_mib), "ricc2", "ccsd(t)", "*",
                     "f12", "*", "cabs", f"b all {BASIS}", "*",
                     "jkbas", f"b all {BASIS}", "*", "*", "*"):
            send(line, quiet=4.0)
        child.terminate(force=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--coord", required=True)
    p.add_argument("--charge", type=int, required=True)
    p.add_argument("--maxcor", type=int, default=600, help="MiB per core")
    p.add_argument("--output-dir", required=True)
    args = p.parse_args()
    if os.path.exists(args.output_dir):
        sys.exit(f"{args.output_dir} already exists -- refusing to overwrite.")
    os.makedirs(args.output_dir)
    coord = os.path.join(args.output_dir, "coord")
    shutil.copyfile(args.coord, coord)
    run_define(args.output_dir, args.charge, args.maxcor,
               os.path.join(args.output_dir, "define_session.log"))
    path = os.path.join(args.output_dir, "control")
    text = open(path).read()
    for group in ("$ricc2", "ccsd(t)", "$rir12", "$cbas", "$cabs", "$jkbas", "$freeze"):
        if group not in text:
            raise RuntimeError(f"control lacks {group} -- check define_session.log")
    check_electrons(text, open(coord).read(), args.charge)
    with open(path, "w") as f:
        f.write(patch_cc_control(text, args.maxcor))
    print(f"CCSD(F12*)(T) template ready in {args.output_dir}")


if __name__ == "__main__":
    main()
