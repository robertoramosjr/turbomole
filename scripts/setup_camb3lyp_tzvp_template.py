#!/usr/bin/env python3
"""
setup_camb3lyp_tzvp_template.py

CAM-B3LYP-D3(BJ)/def2-TZVP variant of setup_hse06_tzvp_template.py (drives
define, adds $senex/$rij/$disp3/$soes). Run with a python that has pexpect
(on access: /usr/bin/python3) and the Turbomole environment sourced.
define does NOT write jbas/auxbasis and leaves $scfiterlimit 30: follow with
make_rij_auxbasis.py and patch_camb3lyp_au_control.py.

Usage:
    /usr/bin/python3 setup_camb3lyp_tzvp_template.py --xyz structure.xyz \
        --charge 0 --nstates 20 --output-dir template_dir
"""

import argparse
import os
import re
import subprocess
import sys
import time


def build_arg_parser():
    parser = argparse.ArgumentParser(
        description="Build a reusable CAM-B3LYP-D3(BJ)/def2-TZVP Turbomole "
                    "template (production level) for one protonation state.")
    parser.add_argument("--xyz", required=True)
    parser.add_argument("--charge", type=int, required=True)
    parser.add_argument("--nstates", type=int, default=20,
                         help="TD-DFT singlet roots [default: 20]")
    parser.add_argument("--scfconv", type=int, default=8,
                         help="SCF energy convergence criterion, as the N "
                              "in $scfconv N (10^-N Hartree) [default: 8, "
                              "].")
    parser.add_argument("--grid", default="m4",
                         help="DFT numerical integration grid size, as "
                              "passed to `grid <value>` in define's dft "
                              "menu (e.g. m3/m4/m5) [default: m4].")
    parser.add_argument("--basis", default="def2-TZVP",
                        help="orbital basis for `b all` (default def2-TZVP; e.g. def2-TZVPD)")
    parser.add_argument("--output-dir", required=True)
    return parser


EXTRA_BLOCK = (
    "$senex\n"
    "$rij\n"
    "$disp3 bj\n"
    "$scfconv {scfconv}\n"
    "$denconv 1d-7\n"
    "$scfinstab rpas\n"
    "$soes\n"
    " a           {nstates}\n"
    "$rpacor 500\n"
)


def advance_to(child, patterns, max_steps=25, step_wait=3):
    import pexpect
    for _ in range(max_steps):
        idx = child.expect(patterns + [pexpect.TIMEOUT], timeout=step_wait)
        if idx < len(patterns):
            return idx
        child.sendline("")
    raise RuntimeError(f"define: did not reach any of {patterns}")


def run_define(work_dir, charge, grid, log_path, basis="def2-TZVP"):
    import pexpect
    child = pexpect.spawn("define", cwd=work_dir, timeout=20, encoding="utf-8")
    with open(log_path, "w") as logf:
        child.logfile = logf

        def send(s, wait=0.8):
            child.sendline(s)
            time.sleep(wait)

        send("")
        send("")
        send("a coord")
        send("*")
        send("no")
        send(f"b all {basis}", wait=2.0)
        send("*", wait=1.0)
        send("eht")
        send("")
        send(str(charge))
        send("")
        # open shell only: define asks about natural orbitals before the general menu
        if child.expect(["NATURAL ORBITALS", pexpect.TIMEOUT], timeout=8) == 0:
            send("n")
        send("dft")
        send("func cam-b3lyp")
        send(f"grid {grid}")
        send("on")
        send("")
        send("*", wait=2.0)
        advance_to(child, ["GENERAL MENU"], max_steps=5, step_wait=3)
        send("*", wait=2.0)
        try:
            child.expect(pexpect.EOF, timeout=25)
        finally:
            child.close()


def main():
    args = build_arg_parser().parse_args()

    try:
        import pexpect  # noqa: F401
    except ImportError:
        sys.exit("This script requires pexpect: pip install pexpect")

    if os.path.exists(args.output_dir):
        raise FileExistsError(f"{args.output_dir} already exists -- refusing to overwrite.")
    os.makedirs(args.output_dir)

    coord_path = os.path.join(args.output_dir, "coord")
    script_dir = os.path.dirname(os.path.abspath(__file__))
    subprocess.run(
        ["python3", os.path.join(script_dir, "xyz_to_coord.py"),
         "--xyz", os.path.abspath(args.xyz), "--output", coord_path],
        check=True,
    )

    log_path = os.path.join(args.output_dir, "define_session.log")
    run_define(args.output_dir, args.charge, args.grid, log_path, args.basis)

    control_path = os.path.join(args.output_dir, "control")
    if not os.path.isfile(control_path):
        raise RuntimeError(f"define did not produce a control file -- check {log_path}")

    with open(control_path) as f:
        text = f.read()
    if "cam-b3lyp" not in text:
        raise RuntimeError(
            f"control does not show the expected cam-b3lyp setup -- "
            f"check {log_path} and {control_path} by hand.")

    # define's own default $scfconv would otherwise duplicate (and
    # potentially conflict with) the $scfconv override added below.
    text = re.sub(r"^\$scfconv\s+\d+\s*\n", "", text, count=1, flags=re.MULTILINE)

    text = text.replace(
        "$end",
        EXTRA_BLOCK.format(nstates=args.nstates, scfconv=args.scfconv) + "$end",
        1,
    )
    with open(control_path, "w") as f:
        f.write(text)

    print(f"Template ready in {args.output_dir}/ (control, basis, auxbasis, mos, "
          f"coord; charge={args.charge}, CAM-B3LYP-D3(BJ)/def2-TZVP, grid "
          f"{args.grid}, scfconv {args.scfconv}, TD-DFT {args.nstates} "
          f"singlet states).")


if __name__ == "__main__":
    main()
