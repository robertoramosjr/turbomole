"""Read the UKS stability result ($scfinstab urpa, escf.out) of each species and write
.stages/STABILITY_OK (or STABILITY_FAIL) in its production dir (regra dura 7).
Stable = escf finished ("escf : all done"), none of the TM 8.0.1 instability warnings in
the output, and the lowest UKS-RPA excitation energy > 0 Eh (manual 8.4.5: urpa = excitations
out of UHF/UKS references; there is no UKS stability keyword, so this is an indirect test).
Only one of the two markers exists afterwards. Usage: python3 check_stab_rad.py <root> <species> [...]"""
import os
import re
import sys

PROD, STAB = "opt-cosmo_def2-TZVP_m06-2x", "stab_m062x"
WARNINGS = ("INSTABILITY DETECTED", "NEGATIVE EXCITATION ENERGY", "has negative eigenvalue",
            "not positive definite", "non-zero imaginary part")


def lowest_eigenvalue(text):
    m = re.search(r"IRREP\s+Vector\s+Eigenvalue.*\n((?:.*\n)+?)\s*\n\s*\n", text)
    if not m:
        raise ValueError("no eigenvalue table in escf.out")
    vals = [float(v.replace("D", "E")) for v in
            re.findall(r"^\s*\S+\s+\d+\s+(-?\d\.\d+D[+-]\d+)", m.group(1), re.M)]
    n_rows = len([l for l in m.group(1).splitlines() if l.strip()])
    if not vals or len(vals) != n_rows:
        raise ValueError("eigenvalue table has rows that could not be parsed")
    return min(vals)


def warnings_in(text):
    return [w for w in WARNINGS if w.lower() in text.lower()]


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
        stages = os.path.join(d, PROD, ".stages")
        try:
            text = open(os.path.join(d, STAB, "escf.out")).read()
            if "escf : all done" not in text:
                raise ValueError("escf did not finish ('escf : all done' missing)")
            warn = warnings_in(text)
            ev = lowest_eigenvalue(text)
            s2 = last_s2(os.path.join(d, PROD))
        except (OSError, ValueError) as e:
            print(f"{s}: ERRO {e}")
            continue
        ok = ev > 0 and not warn
        os.makedirs(stages, exist_ok=True)
        for m in ("STABILITY_OK", "STABILITY_FAIL"):
            if os.path.exists(os.path.join(stages, m)):
                os.remove(os.path.join(stages, m))
        open(os.path.join(stages, "STABILITY_OK" if ok else "STABILITY_FAIL"), "w").write(
            f"lowest_rpa_excitation={ev:.6e} Eh  <S*S>={s2}  warnings={warn or 'none'}  (escf urpa, M06-2X)\n")
        verdict = "ESTAVEL" if ok else "INSTAVEL"
        print(f"{s}: {verdict} lowest={ev:.4e} Eh <S*S>={s2} warnings={warn or 'none'}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
