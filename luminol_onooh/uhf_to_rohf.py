#!/usr/bin/env python3
"""Turn a converged high-spin UHF TURBOMOLE folder into a ROHF input.

The UHF alpha orbitals become the ROHF starting orbitals. Edits control in
place and writes mos; run dscf (then ccsdf12) afterwards.

Usage: python3 uhf_to_rohf.py [DIR]
"""
import os
import re
import sys

DROP = ("$uhfmo_alpha", "$uhfmo_beta", "$uhf", "$alpha shells", "$beta shells",
        "$scfmo", "$last", "$orbital_max_rnorm", "$ssquare", "$charge from",
        "$dipole")


def occupied(control, spin):
    match = re.search(r"^\$%s shells\s*\n\s*a\s+1-(\d+)\s*\(\s*1\s*\)" % spin,
                      control, re.M)
    if not match:
        raise ValueError(f"expected a single C1 block of occupied {spin} orbitals")
    return int(match.group(1))


def rohf_control(control):
    """Return control with the UHF occupation replaced by a high-spin ROHF one."""
    alpha, beta = occupied(control, "alpha"), occupied(control, "beta")
    if alpha <= beta:
        raise ValueError("no unpaired alpha electrons")
    groups = re.split(r"^(?=\$)", control, flags=re.M)
    kept = [g for g in groups
            if not g.startswith("$end")
            and not any(g.split("\n")[0].strip() == d or g.startswith(d + " ")
                        for d in DROP)]
    nopen = alpha - beta
    first = beta + 1
    opened = str(first) if nopen == 1 else f"{first}-{alpha}"
    occupation = 1
    roothaan_a, roothaan_b = 1, 2
    block = (f"$scfmo    file=mos\n"
             f"$closed shells\n a       1-{beta}      ( 2 )\n"
             f"$open shells type=1\n a       {opened}      ( {occupation} )\n"
             f"$roothaan 1\n a = {roothaan_a}  b = {roothaan_b}\n$end\n")
    return "".join(kept) + block


def main():
    folder = sys.argv[1] if len(sys.argv) > 1 else "."
    with open(os.path.join(folder, "control")) as handle:
        control = rohf_control(handle.read())
    with open(os.path.join(folder, "alpha")) as handle:
        orbitals = handle.read().replace("$uhfmo_alpha", "$scfmo", 1)
    with open(os.path.join(folder, "mos"), "w") as handle:
        handle.write(orbitals)
    with open(os.path.join(folder, "control"), "w") as handle:
        handle.write(control)


if __name__ == "__main__":
    main()
