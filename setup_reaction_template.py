#!/usr/bin/env python3
"""
setup_reaction_template.py

Build one Turbomole job directory (coord + control + basis + auxbasis +
mos or alpha/beta) for reaction-path work: minima, transition states and
frequencies, optionally embedded in COSMO-GCM water.

`define` is driven with pexpect (same robust `advance_to` pattern as
scripts/setup_metal_complex_template.py). define detects the electron-count
parity from coord + charge and switches to UHF (lowest multiplicity) on its
own, so open-shell radicals (.OH, .NO2, LH., CO3.-) need no extra input.
After define, `patch_control` edits the control text:

  - $scfiterlimit 1500 (user rule, never the define default of 30), $denconv 1d-7
  - $maxcor 500 MiB per_core and $ricore 4000 (harpia: 900 MB/CPU limit)
  - $statpt with the Paper-1 tight thresholds; itrvec k + hssupdate powell
    for transition-state searches (jobex -trans)
  - $cosmo with solvent=water (eps 80.10, refind 1.3334) and gauss (GCM,
    manual 8.0 L9190, L12611-12629), written by text instead of cosmoprep
  - $disp3 -bj / $disp3 (zero damping) / none, and $senex when requested

Manual references: Turbomole_Manual_8-0.md L3043 (itrvec), L4154
(LibXC names wb97x-d, wb97m-v, m06-2x), L4743 ($disp3 -bj), L12611 ($cosmo).

Usage:
    python ~/work_turbomole/scripts/setup_reaction_template.py \\
        --xyz onooh_cis.xyz --charge 0 --functional pbe0 --ri rijk \\
        --disp d3bj --cosmo --output-dir onooh_cis/opt_def2-TZVP_pbe0

    # transition-state search input (follow Hessian mode 1 in statpt order)
    python ~/work_turbomole/scripts/setup_reaction_template.py \\
        --xyz ts_guess.xyz --charge -1 --functional wb97x-d --ri senex \\
        --disp none --cosmo --itrvec 1 --output-dir ts1/ts_def2-TZVP_wb97x-d
"""

import argparse
import os
import re
import shutil
import subprocess
import sys
import time

STATPT_TIGHT = (
    "   threchange   1.0d-7\n"
    "   thrmaxgrad   5.0d-4\n"
    "   thrrmsgrad   2.0d-4\n"
    "   thrmaxdispl  5.0d-4\n"
    "   thrrmsdispl  2.0d-4\n"
)
COSMO_BLOCK = "$cosmo\n   solvent=water\n   gauss\n"
MANAGED = ("scfiterlimit", "denconv", "maxcor", "ricore", "cosmo", "statpt")


def _drop_group(text, key):
    """Remove a $key data group: its line plus following non-$ lines."""
    pattern = rf"^\${key}\b[^\n]*\n(?:(?!\$)[^\n]*\n)*"
    return re.sub(pattern, "", text, flags=re.MULTILINE)


def patch_control(text, *, cosmo, maxcor_mib=500, ricore=4000,
                  scfiterlimit=1500, statpt_tight=True, itrvec=0, epsilon=None):
    """Return control text with the managed data groups (re)written once.

    Idempotent: managed groups are removed first and appended before $end.
    """
    for key in MANAGED:
        text = _drop_group(text, key)
    text = re.sub(r"^\$end\s*$\n?", "", text, flags=re.MULTILINE)
    if not text.endswith("\n"):
        text += "\n"
    extra = (f"$scfiterlimit {scfiterlimit}\n"
             "$denconv 1d-7\n"
             f"$maxcor {maxcor_mib} MiB per_core\n"
             f"$ricore {ricore}\n")
    statpt = STATPT_TIGHT if statpt_tight else ""
    if itrvec:
        statpt += f"   itrvec {itrvec}\n   hssupdate powell\n"
    if statpt:
        extra += "$statpt\n" + statpt
    if cosmo:
        extra += COSMO_BLOCK if epsilon is None else (
            f"$cosmo\n   epsilon={epsilon}\n   refind=1.3334\n   gauss\n")
    return text + extra + "$end\n"


def add_disp_senex(text, disp, senex):
    """Write $disp3 (d3bj/d3zero) and $senex groups; replaced if present."""
    text = _drop_group(text, "disp3")
    lines = ""
    if disp == "d3bj":
        lines += "$disp3 -bj\n"
    elif disp == "d3zero":
        lines += "$disp3\n"
    if senex and "$senex" not in text:
        lines += "$senex\n"
    return text.replace("$end", lines + "$end", 1)


def add_radsize(text, radsize):
    """Write 'radsize N' inside $dft (manual 8.0 L3890: r2SCAN wants 8)."""
    text = re.sub(r"^\s*radsize\s+\d+\s*\n", "", text, flags=re.MULTILINE)
    return re.sub(r"^\$dft[^\n]*\n", lambda m: m.group(0) + f"   radsize   {radsize}\n",
                  text, count=1, flags=re.MULTILINE)


def check_composite(functional, basis, disp):
    """r2SCAN-3c is defined with def2-mTZVPP and carries its own D4 + gCP."""
    if functional == "r2scan-3c" and (basis != "def2-mTZVPP" or disp != "none"):
        raise ValueError("r2scan-3c requires --basis def2-mTZVPP --disp none")


ATOMIC_NUMBER = {"h": 1, "he": 2, "li": 3, "be": 4, "b": 5, "c": 6, "n": 7, "o": 8,
                 "f": 9, "ne": 10, "na": 11, "mg": 12, "al": 13, "si": 14, "p": 15,
                 "s": 16, "cl": 17, "ar": 18, "k": 19, "ca": 20, "sc": 21, "ti": 22,
                 "v": 23, "cr": 24, "mn": 25, "fe": 26, "co": 27, "ni": 28, "cu": 29,
                 "zn": 30, "ga": 31, "ge": 32, "as": 33, "se": 34, "br": 35, "kr": 36}


def check_electrons(control_text, coord_text, charge):
    """Occupied electrons in control must equal sum(Z) - charge (all-electron).
    Skipped (with a warning) for ECP runs (Z > 36) or unknown elements."""
    if "$ecp" in control_text:
        print("WARNING: $ecp in control; electron-count guard skipped")
        return
    block = coord_text.split("$coord", 1)[1].split("$", 1)[0]
    try:
        nuclear = sum(ATOMIC_NUMBER[line.split()[3].lower()]
                      for line in block.split("\n")[1:] if len(line.split()) >= 4)
    except KeyError as e:
        print(f"WARNING: element {e} not in ATOMIC_NUMBER; electron-count guard skipped")
        return
    electrons = 0
    for group in ("closed shells", "alpha shells", "beta shells"):
        m = re.search(rf"^\${group}\s*\n((?:(?!\$).*\n)*)", control_text, re.MULTILINE)
        if not m:
            continue
        for ranges, occ in re.findall(r"^\s*\S+\s+([\d,\-]+)\s+\(\s*(\d+)\s*\)",
                                      m.group(1), re.MULTILINE):
            for part in ranges.split(","):
                lo, _, hi = part.partition("-")
                electrons += (int(hi or lo) - int(lo) + 1) * int(occ)
    if electrons != nuclear - charge:
        raise ValueError(f"control has {electrons} electrons, expected {nuclear - charge} "
                         f"(sum Z {nuclear}, charge {charge})")
    return electrons


def build_arg_parser():
    p = argparse.ArgumentParser(
        description="Build a Turbomole reaction-path template (optional COSMO-GCM).")
    p.add_argument("--xyz", help="Input geometry in Angstrom (xyz).")
    p.add_argument("--coord", help="Existing Turbomole coord file (alternative to --xyz).")
    p.add_argument("--charge", type=int, required=True)
    p.add_argument("--functional", required=True,
                   help="define functional name, e.g. pbe0, b3-lyp, wb97x-d, m06-2x, "
                        "wb97m-v, hse06, r2scan-3c")
    p.add_argument("--basis", default="def2-TZVP")
    p.add_argument("--grid", default="m4")
    p.add_argument("--ri", choices=["rij", "rijk", "senex"], default="rij",
                   help="rij: RI-J; rijk: RI-J + RI-K; senex: RI-J + $senex")
    p.add_argument("--disp", choices=["d3bj", "d3zero", "none"], default="d3bj")
    p.add_argument("--cosmo", action=argparse.BooleanOptionalAction, default=True)
    p.add_argument("--epsilon", type=float, default=None,
                   help="COSMO permittivity (refind 1.3334); default: solvent=water (80.10)")
    p.add_argument("--itrvec", type=int, default=0,
                   help="Transition vector index (statpt order) for jobex -trans; 0 = minimum")
    p.add_argument("--scfconv", type=int, default=None, help="Override $scfconv")
    p.add_argument("--ricore", type=int, default=4000, help="$ricore in MB")
    p.add_argument("--output-dir", required=True)
    return p


def advance_to(child, patterns, max_steps=30, step_wait=3):
    import pexpect
    for _ in range(max_steps):
        idx = child.expect(patterns + [pexpect.TIMEOUT], timeout=step_wait)
        if idx < len(patterns):
            return idx
        child.sendline("")
    raise RuntimeError(f"define: did not reach any of {patterns}")


def run_define(work_dir, charge, functional, basis, grid, ri, log_path):
    import pexpect
    child = pexpect.spawn("define", cwd=work_dir, timeout=25, encoding="utf-8")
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
        send("eht", wait=1.0)
        send("y", wait=1.0)  # default Hueckel parameters, asked BEFORE the charge
        send(str(charge), wait=1.0)
        advance_to(child, ["GENERAL MENU"], max_steps=30, step_wait=4)

        send("dft", wait=1.0)
        send(f"func {functional}", wait=1.0)
        send(f"grid {grid}", wait=1.0)
        send("on", wait=1.5)
        send("", wait=1.0)

        send("ri", wait=1.0)
        send("on", wait=1.5)
        send("m", wait=1.0)
        send("", wait=1.0)
        send("", wait=1.0)

        if ri == "rijk":
            advance_to(child, ["GENERAL MENU"], max_steps=10, step_wait=3)
            send("rijk", wait=1.0)
            advance_to(child, ["ENTER RIJK-OPTION", "jkbas"], max_steps=10, step_wait=3)
            send("jkbas", wait=2.0)
            send("", wait=1.0)
            send("", wait=1.0)
            send("", wait=1.0)

        send("*", wait=2.0)
        advance_to(child, ["GENERAL MENU"], max_steps=10, step_wait=3)
        send("*", wait=2.0)
        try:
            child.expect(pexpect.EOF, timeout=25)
        finally:
            child.close()


def main():
    args = build_arg_parser().parse_args()
    if bool(args.xyz) == bool(args.coord):
        sys.exit("give exactly one of --xyz or --coord")
    try:
        import pexpect  # noqa: F401
    except ImportError:
        sys.exit("This script requires pexpect: pip install pexpect")

    check_composite(args.functional, args.basis, args.disp)

    if os.path.exists(args.output_dir):
        raise FileExistsError(f"{args.output_dir} already exists -- refusing to overwrite.")
    os.makedirs(args.output_dir)
    coord = os.path.join(args.output_dir, "coord")
    if args.coord:
        shutil.copyfile(args.coord, coord)
    else:
        here = os.path.dirname(os.path.abspath(__file__))
        subprocess.run([sys.executable, os.path.join(here, "scripts", "xyz_to_coord.py"),
                        "--xyz", args.xyz, "--output", coord], check=True)

    log_path = os.path.join(args.output_dir, "define_session.log")
    run_define(args.output_dir, args.charge, args.functional, args.basis,
               args.grid, args.ri, log_path)

    control_path = os.path.join(args.output_dir, "control")
    if not os.path.isfile(control_path):
        raise RuntimeError(f"define did not produce a control file -- check {log_path}")
    text = open(control_path).read()
    if args.functional not in text:
        raise RuntimeError(f"control lacks functional {args.functional} -- check {log_path}")
    if args.ri == "rijk" and "$rik" not in text:
        raise RuntimeError(f"control lacks $rik -- check {log_path}")

    check_electrons(text, open(coord).read(), args.charge)

    text = add_disp_senex(text, args.disp, args.ri == "senex")
    text = patch_control(text, cosmo=args.cosmo, itrvec=args.itrvec, ricore=args.ricore,
                         epsilon=args.epsilon)
    if args.scfconv:
        text = re.sub(r"^\$scfconv\s+\d+", f"$scfconv   {args.scfconv}", text, flags=re.MULTILINE)
    if args.functional.startswith("r2scan"):
        text = add_radsize(text, 8)
    with open(control_path, "w") as f:
        f.write(text)
    shell = "UHF" if re.search(r"^\$uhf\b", text, re.MULTILINE) else "RHF"
    print(f"Template ready in {args.output_dir}/: {args.functional}/{args.basis}, "
          f"charge {args.charge}, {shell}, ri={args.ri}, disp={args.disp}, "
          f"cosmo={'GCM water' if args.cosmo else 'off'}, itrvec={args.itrvec}")


if __name__ == "__main__":
    main()
