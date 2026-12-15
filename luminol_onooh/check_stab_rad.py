"""Read the UKS stability result ($scfinstab urpa, escf.out) of each species and write
.stages/STABILITY_OK (or STABILITY_FAIL) in its production dir (regra dura 7).
Stable = lowest UKS-RPA excitation energy (escf urpa, manual §8.4.5: urpa = excitations out of UHF/UKS references; there is no UKS stability keyword) > 0 Eh => no real instability. Also records <S*S>.
Usage: python3 check_stab_rad.py <root> <species> [...]"""
import os
import re
import sys

PROD, STAB = "opt-cosmo_def2-TZVP_m06-2x", "stab_m062x"


def lowest_eigenvalue(text):
    m = re.search(r"IRREP\s+Vector\s+Eigenvalue.*\n((?:.*\n)+?)\s*\n\s*\n", text)
    if not m:
        raise ValueError("no eigenvalue table in escf.out")
    vals = [float(v.replace("D", "E")) for v in re.findall(r"^\s*\w+\s+\d+\s+(-?\d\.\d+D[+-]\d+)", m.group(1), re.M)]
    if not vals:
        raise ValueError("empty eigenvalue table")
    return min(vals)


def last_s2(directory):
    for name in ("job.last", "jobex.out", "ridft.out"):
        p = os.path.join(directory, name)
        if os.path.isfile(p):
            found = re.findall(r"<S\*S>\s+(\S+)", open(p, errors="ignore").read())
            if found:
                return found[-1]
    raise ValueError("no <S*S> found")


def main(root, species):
    for s in species:
        d = os.path.join(root, s)
        try:
            ev = lowest_eigenvalue(open(os.path.join(d, STAB, "escf.out")).read())
            s2 = last_s2(os.path.join(d, PROD))
        except (OSError, ValueError, IndexError) as e:
            print(f"{s}: ERRO {e}"); continue
        ok = ev > 0
        os.makedirs(os.path.join(d, PROD, ".stages"), exist_ok=True)
        open(os.path.join(d, PROD, ".stages", "STABILITY_OK" if ok else "STABILITY_FAIL"), "w").write(
            f"lowest_rpa_excitation={ev:.6e} Eh  <S*S>={s2}  (escf urpa, M06-2X)\n")
        print(f"{s}: {"ESTAVEL" if ok else "INSTAVEL"} lowest={ev:.4e} Eh <S*S>={s2}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
