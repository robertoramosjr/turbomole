#!/usr/bin/env python3
"""Write the appendix of results.tex from the CSV files of export_metal_tables.py.

The appendix replaces whatever lies between the BEGIN/END APPENDIX markers (or is
inserted before \\end{document} the first time), so the script can be rerun.

Usage:
    python export_appendix_tex.py [--tables results_tables] [--tex results.tex]
"""
import argparse
import csv
import math
from pathlib import Path

BEGIN, END = "% BEGIN APPENDIX (generated)", "% END APPENDIX (generated)"
METALS = ("Ni", "Zn", "Cu")
CHARACTER = {"ring ip": "ring ip", "ring oop": "ring oop", "γ(X–H)": r"$\gamma$(X--H)",
             "δ(X–H)": r"$\delta$(X--H)", "ν(C=N)": r"$\nu$(C=N)", "ν(C–O)": r"$\nu$(C--O)",
             "ν(M–L)": r"$\nu$(M--L)", "ν(X–H)": r"$\nu$(X--H)"}
# CSV quantity -> (label, number format)
SUMMARY = [
    ("E_SCF_Eh", r"$E_\mathrm{SCF}$ ($E_\mathrm{h}$)", ".6f"),
    ("ZPE_kJ_mol (freeh, scaled 0.9914)", "ZPE, scaled (kJ/mol)", ".1f"),
    ("ZPE_kJ_mol (unscaled)", "ZPE, unscaled (kJ/mol)", ".1f"),
    ("chem_pot_corr_298K_kJ_mol", r"$G_\mathrm{corr}$ (kJ/mol)", ".2f"),
    ("G_298K_kJ_mol", r"$G$ (kJ/mol)", ".2f"),
    ("energy_corr_298K_kJ_mol", "Thermal energy correction (kJ/mol)", ".2f"),
    ("enthalpy_corr_298K_kJ_mol", "Enthalpy correction (kJ/mol)", ".2f"),
    ("entropy_298K_kJ_mol_K", r"$S$ (kJ/mol/K)", ".4f"),
    ("Cv_kJ_mol_K", r"$C_V$ (kJ/mol/K)", ".4f"),
    ("Cp_kJ_mol_K", r"$C_p$ (kJ/mol/K)", ".4f"),
    ("HOMO_eV (global)", "HOMO (eV)", ".3f"),
    ("LUMO_eV (global)", "LUMO (eV)", ".3f"),
    ("HOMO_LUMO_gap_eV", "HOMO--LUMO gap (eV)", ".3f"),
    ("HOMO_alpha_eV", r"HOMO $\alpha$ (eV)", ".3f"),
    ("LUMO_alpha_eV", r"LUMO $\alpha$ (eV)", ".3f"),
    ("HOMO_beta_eV", r"HOMO $\beta$ (eV)", ".3f"),
    ("LUMO_beta_eV", r"LUMO $\beta$ (eV)", ".3f"),
    ("dipole_moment_D", "Dipole moment (D)", ".3f"),
    ("static_polarisability_iso_au", "Static polarisability, isotropic (a.u.)", ".1f"),
    ("static_polarisability_aniso_au", "Static polarisability, anisotropy (a.u.)", ".1f"),
    ("metal_charge_Mulliken_e", "Metal charge, Mulliken ($e$)", "+.3f"),
    ("metal_charge_Loewdin_e", r"Metal charge, L\"owdin ($e$)", "+.3f"),
    ("metal_spin_Mulliken", "Metal spin population, Mulliken", ".2f"),
    ("metal_spin_Loewdin", r"Metal spin population, L\"owdin", ".2f"),
    ("S2", r"$\langle S^2\rangle$", ".3f"),
    ("lowest_vibrational_mode_cm-1", r"Lowest mode (cm$^{-1}$)", ".2f"),
]


NOTE_ESCAPES = {"_": r"\_", "%": r"\%", "cm-1": r"cm$^{-1}$", "-0.0153": r"$-0.0153$"}


def notes(folder):
    """The Notes sheet of the workbook as an itemised list, plus the attached workbook."""
    from openpyxl import load_workbook
    items = []
    for (line,) in load_workbook(folder / "metal_complexes_data.xlsx")["Notes"].iter_rows(values_only=True):
        for old, new in NOTE_ESCAPES.items():
            line = line.replace(old, new)
        items.append(r"\item " + line)
    path = (folder / "metal_complexes_data.xlsx").as_posix()
    return "\n".join([
        r"The tables below reproduce the workbook \textattachfile{" + path + r"}{\texttt{metal\_complexes\_data.xlsx}},",
        r"which is attached to this PDF (click the file name). The element-projected DOS curves",
        r"(sheets \texttt{PDOS\_Ni}, \texttt{PDOS\_Zn} and \texttt{PDOS\_Cu}, 3000 points each) are only in the",
        r"attached file.", r"\begin{itemize}", *items, r"\end{itemize}", ""])


def read(folder, name):
    with open(folder / f"{name}.csv", newline="") as handle:
        return list(csv.DictReader(handle))


def num(text, fmt):
    try:
        value = float(text)
    except ValueError:
        return "--"
    out = format(value, fmt)
    return f"${out}$" if out.startswith(("-", "+")) else out


def sci(text):
    value = float(text)
    if value == 0:
        return "0"
    exp = math.floor(math.log10(abs(value)))
    mant = f"{value / 10**exp:.2f}"
    if mant == "10.00":
        mant, exp = "1.00", exp + 1
    return rf"${mant}\times10^{{{exp}}}$"


def longtable(spec, header, rows, caption, label):
    head = " & ".join(header) + r" \\"
    return "\n".join([
        rf"\begin{{longtable}}{{{spec}}}",
        rf"\caption{{{caption}}}\label{{{label}}}\\",
        r"\toprule", head, r"\midrule", r"\endfirsthead",
        rf"\multicolumn{{{len(header)}}}{{l}}{{\small Table~\thetable\ (continued)}}\\",
        r"\toprule", head, r"\midrule", r"\endhead",
        r"\bottomrule", r"\endfoot",
        *[" & ".join(row) + r" \\" for row in rows],
        r"\end{longtable}", ""])


def summary(folder):
    data = {row["quantity"]: row for row in read(folder, "Summary")}
    rows = [[label] + [num(data[key][m], fmt) for m in METALS] for key, label, fmt in SUMMARY]
    text = lambda key, m: data[key][m].replace("-0.", "$-$0.").replace("n/a", "--")
    for key, label in (("ground_state", "Ground state"), ("Hessian", "Hessian"),
                       ("lowest_stability_eigenvalue_singlet", "Lowest stability eigenvalue, singlet"),
                       ("lowest_stability_eigenvalue_triplet", "Lowest stability eigenvalue, triplet")):
        rows.append([label] + [text(key, m) for m in METALS])
    return longtable("lccc", ["Quantity", *METALS], rows,
                     r"Summary of the computed quantities (HSE06/def2-TZVP-D3(BJ), gas phase, \SI{298.15}{K}). "
                     "Absolute energies of different metals are not comparable.", "tab:app-summary")


def geometry(folder):
    rows = []
    for r in read(folder, "Geometry"):
        atoms = r["atoms"].replace("...", r"$\cdots$").replace("-", "--")
        if r["type"].startswith("tau4"):
            rows.append([r["complex"], r"$\tau_4$", num(r["value"], ".3f")])
        elif r["type"].startswith("angle"):
            rows.append([r["complex"], atoms + " (deg)", num(r["value"], ".2f")])
        else:
            rows.append([r["complex"], atoms + r" (\si{\angstrom})", num(r["value"], ".3f")])
    return longtable("llc", ["Complex", "Parameter", "Value"], rows,
                     r"Coordination geometry. $\tau_4 = 0$ for square planar and 1 for tetrahedral.",
                     "tab:app-geom")


def uvvis(folder, metal):
    rows = []
    for r in read(folder, f"UVvis_{metal}"):
        contrib = r["main_contributions (occ->virt, a=alpha, b=beta)"]
        contrib = contrib.replace("->", r"$\to$").replace("%", r"\%")
        rows.append([r["state"], num(r["energy_eV"], ".3f"), num(r["wavelength_nm"], ".1f"),
                     num(r["wavenumber_cm-1"], ".0f"),
                     num(r["f_length"], ".4f"), num(r["f_velocity"], ".4f"), contrib])
    spin = r" The letters a and b denote $\alpha$ and $\beta$ orbitals." if metal == "Cu" else ""
    return longtable(r"rccccc>{\raggedright\arraybackslash}p{68mm}",
                     ["State", "$E$ (eV)", r"$\lambda$ (nm)", r"$\tilde\nu$ (cm$^{-1}$)", r"$f_\mathrm{len}$", r"$f_\mathrm{vel}$",
                      r"Main contributions (occ.$\to$virt.)"], rows,
                     f"TD-DFT excitations of the {metal} complex.{spin}", f"tab:app-uv-{metal.lower()}")


def vibrations(folder, metal):
    rows = [[r["mode"], num(r["wavenumber_cm-1"], ".2f"), num(r["IR_intensity_km_mol-1"], ".2f"),
             num(r["d_alpha_iso_au"], ".4f"), num(r["d_anisotropy_au"], ".4f"),
             num(r["depolarisation_ratio"], ".3f"),
             sci(r["Raman_sigma_perp_perp_A2_sr-1"]), sci(r["Raman_sigma_par_par_A2_sr-1"]),
             sci(r["Raman_sigma_unpolarised_90deg_A2_sr-1"]),
             CHARACTER[r["dominant_character"]]] for r in read(folder, f"IR_Raman_{metal}")]
    hessian = "analytical Hessian, preliminary" if metal == "Ni" else "numerical Hessian"
    table = longtable("rrrrrrcccl",
                      ["Mode", r"$\tilde\nu$", r"$I_\mathrm{IR}$", r"$\bar\alpha'$", r"$\gamma'$", r"$\rho$",
                       r"$\sigma_{\perp\perp}$", r"$\sigma_{\parallel\parallel}$", r"$\sigma_\mathrm{unp}$",
                       "Character"], rows,
                      rf"Harmonic vibrational modes of the {metal} complex ({hessian}; unscaled). "
                      r"$\tilde\nu$ in cm$^{-1}$; $I_\mathrm{IR}$ in km/mol; $\bar\alpha'$ and $\gamma'$: derivatives "
                      r"of the isotropic polarisability and of its anisotropy (a.u.); $\rho$: depolarisation ratio; "
                      r"$\sigma$: Raman cross sections in \si{\angstrom\squared}/sr (\SI{514.5}{nm}).",
                      f"tab:app-vib-{metal.lower()}")
    return "\n".join([r"{\footnotesize\setlength{\tabcolsep}{2.5pt}", table + "}", ""])


def coordinates(folder):
    data = read(folder, "Coordinates")
    out = []
    for metal in METALS:
        rows = [[r["atom"], r["element"], *(num(r[k], ".6f") for k in ("x_A", "y_A", "z_A"))]
                for r in data if r["complex"] == metal]
        out.append(longtable("rlrrr", ["Atom", "El.", r"$x$ (\si{\angstrom})", r"$y$ (\si{\angstrom})",
                                       r"$z$ (\si{\angstrom})"], rows,
                             f"Optimised Cartesian coordinates of the {metal} complex.",
                             f"tab:app-xyz-{metal.lower()}"))
    return "\n".join(out)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--tables", type=Path, default=Path("results_tables"))
    p.add_argument("--tex", type=Path, default=Path("results.tex"))
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    t = args.tables
    parts = [BEGIN, r"\clearpage", r"\appendix",
             r"\section{Tabulated data}", r"\small",
             r"\subsection{Notes}", notes(t),
             r"\subsection{Energies, thermochemistry and electronic properties}", summary(t),
             r"\subsection{Coordination geometry}", geometry(t),
             r"\subsection{Cartesian coordinates}", coordinates(t),
             r"\subsection{Infrared and Raman data}", *[vibrations(t, m) for m in METALS],
             r"\subsection{Electronic excitations}", *[uvvis(t, m) for m in METALS], END]
    block = "\n".join(parts)
    text = args.tex.read_text()
    if BEGIN in text:
        text = text[:text.index(BEGIN)] + block + text[text.index(END) + len(END):]
    else:
        text = text.replace(r"\end{document}", block + "\n\n" + r"\end{document}")
    for package in ("longtable", "array", "attachfile2"):
        line = rf"\usepackage{{{package}}}"
        if line not in text:
            text = text.replace(r"\usepackage{booktabs}", r"\usepackage{booktabs}" + "\n" + line)
    args.tex.write_text(text)
    print(f"appendix written to {args.tex}")


if __name__ == "__main__":
    main()
