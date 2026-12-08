#!/usr/bin/env python3
"""Collect the HSE06 results of the Ni/Zn/Cu complexes into one xlsx plus CSV files.

Usage:
    python export_metal_tables.py [--root metal_complexes] [--output results_tables]

Every number is parsed from the TURBOMOLE outputs, except the stability
eigenvalues and Cu metal spin populations (STABILITY / CU_SPIN below).
Requires numpy and openpyxl, and turbo_plot/scripts/ir_mode_labels.py.
"""
import argparse
import csv
import re
import sys
from pathlib import Path

import numpy as np
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font

METALS = {"Ni": "Ni-singleto", "Zn": "Zn-singleto", "Cu": "Cu-dupleto"}
RAMAN_DIR = {"Ni": "gpu_test/ni_raman_egrad", "Zn": "Zn-singleto/raman_egrad", "Cu": "Cu-dupleto/raman_egrad"}
FREEH = {"Ni": "gpu_test/ni_aoforce/freeh.out", "Zn": "thermo/freeh_Zn/freeh.out", "Cu": "thermo/freeh_Cu/freeh.out"}
STABILITY = {"Ni": ("+0.0770", "-0.0153"), "Zn": ("+0.1225", "+0.0643"), "Cu": ("+0.0496 (urpa)", "n/a")}
CU_SPIN = ("0.60", "0.65")  # Mulliken, Loewdin
BOHR2_TO_A2 = 0.28002852
HARTREE_KJ = 2625.4996


def find(pattern, text, which=0):
    return re.findall(pattern, text, re.M)[which]


def vibrations(path):
    out = {}
    for line in path.read_text().splitlines():
        if line.startswith(("$", "#")):
            continue
        parts = line.split()
        nums = [p for p in parts[1:] if re.fullmatch(r"-?\d+\.\d+", p)]
        if len(nums) >= 2:
            out[int(parts[0])] = (float(nums[0]), float(nums[1]))
    return out


def raman(path):
    out = {}
    for line in path.read_text().splitlines():
        parts = line.replace("D", "E").split()
        if line.startswith(("#", "$")) or len(parts) != 8 or parts[1] != "a":
            continue
        out[int(parts[0])] = (float(parts[2]),) + tuple(float(p) for p in parts[4:])
    return out


def vib_table(root, metal, labels):
    folder = root / RAMAN_DIR[metal]
    vib, ram = vibrations(folder / "vibspectrum"), raman(folder / "raman_spectrum.dat")
    fractions = labels.decompose(folder)
    rows = []
    for mode, (nu, da, dg, tt, ii) in sorted(ram.items()):
        assert abs(vib[mode][0] - nu) < 0.01, f"{metal} mode {mode}: IR/Raman frequency mismatch"
        den = 45 * da**2 + 4 * dg**2
        rows.append([mode - 6, nu, vib[mode][1], da, dg, 3 * dg**2 / den if den else None,
                     tt * BOHR2_TO_A2, ii * BOHR2_TO_A2, 0.5 * (tt + 3 * ii) * BOHR2_TO_A2,
                     labels.mode_label(fractions[mode]) if mode in fractions else ""])
    assert len(rows) == 195, f"{metal}: {len(rows)} modes"
    header = ["mode", "wavenumber_cm-1", "IR_intensity_km_mol-1", "d_alpha_iso_au", "d_anisotropy_au",
              "depolarisation_ratio", "Raman_sigma_perp_perp_A2_sr-1", "Raman_sigma_par_par_A2_sr-1",
              "Raman_sigma_unpolarised_90deg_A2_sr-1", "dominant_character"]
    return header, rows


def uv_table(path):
    text = path.read_text()
    blocks = re.split(r"^\s+\d+ (?:singlet )?a excitation\s*$", text, flags=re.M)[1:]
    rows = []
    for n, block in enumerate(blocks, 1):
        value = lambda key: float(find(re.escape(key) + r"\s+(\S+)", block))
        f_vel = float(find(r"Oscillator strength:\s+velocity representation:\s+(\S+)", block))
        f_len = float(find(r"Oscillator strength:[\s\S]*?length representation:\s+(\S+)", block))
        part = block.split("|coeff.|^2*100")[1].split("Change of electron number")[0]
        contribs = []
        for line in part.strip().splitlines()[:3]:
            t = line.split()
            if not t:
                break
            if "alpha" in t or "beta" in t:
                contribs.append(f"{t[0]}{t[2][0]}->{t[4]}{t[6][0]} {t[-1]}%")
            else:
                contribs.append(f"{t[0]}->{t[3]} {t[-1]}%")
        rows.append([n, value("Excitation energy / eV:"), value("Excitation energy / nm:"),
                     value("Excitation energy / cm^(-1):"), f_len, f_vel, "; ".join(contribs)])
    assert len(rows) == 30, f"{path}: {len(rows)} states"
    header = ["state", "energy_eV", "wavelength_nm", "wavenumber_cm-1", "f_length", "f_velocity",
              "main_contributions (occ->virt, a=alpha, b=beta)"]
    return header, rows


def summary_table(root):
    data = {}
    for metal, folder in METALS.items():
        calc = root / folder / "hse06_m4_d3"
        scf = (calc / "ridft_tight.out").read_text()
        egrad = (root / RAMAN_DIR[metal] / "egrad.out").read_text()
        freeh = (root / FREEH[metal]).read_text()
        pop = (root / "pop_stage" / folder / "pop.out").read_text()
        e_scf = float(find(r"total energy\s+=\s+(-\d+\.\d+)", scf, -1))
        zpe = float(find(r"zpe=\s+([\d.]+)", freeh))
        thermo = find(r"^\s*298\.15\s+0\.1000000\s+\S+\s+\S+\s+\S+\s+(\S+)\s+(\S+)\s+(\S+)", freeh)
        cv_cp_h = find(r"^\s*298\.15\s+0\.1000000\s+(0\.\d+)\s+(0\.\d+)\s+(\S+)", freeh)
        chem, energy, entropy = map(float, thermo)
        cv, cp, enthalpy = map(float, cv_cp_h)
        freqs = vibrations(root / RAMAN_DIR[metal] / "vibspectrum")
        zpe_raw = 0.5 * 0.011962657 * sum(v[0] for v in freqs.values())
        levels = (root / folder / "spectra" / "dos_gap.dat")
        if metal == "Cu":
            g = levels.read_text().split("\n")[1].split()
            orb = {"HOMO_alpha_eV": g[0], "LUMO_alpha_eV": g[1], "HOMO_beta_eV": g[2], "LUMO_beta_eV": g[3]}
        else:
            orb = {}
        homo = float(find(r"HOMO\s+:\s+\S+ H =\s+(\S+) eV", scf, -1))
        gap = float(find(r"HOMO-LUMO gap:\s+\S+ H =\s+\+?(\S+) eV", scf, -1))
        js = __import__("json").loads((root / "results_figs" / "results_data.json").read_text())[metal]
        d = {
            "ground_state": "doublet (UKS)" if metal == "Cu" else "singlet (RKS)",
            "E_SCF_Eh": e_scf,
            "ZPE_kJ_mol (freeh, scaled 0.9914)": zpe,
            "ZPE_kJ_mol (unscaled)": round(zpe_raw, 1),
            "chem_pot_corr_298K_kJ_mol": chem,
            "G_298K_kJ_mol": round(e_scf * HARTREE_KJ + chem, 2),
            "energy_corr_298K_kJ_mol": energy,
            "enthalpy_corr_298K_kJ_mol": enthalpy,
            "entropy_298K_kJ_mol_K": entropy,
            "Cv_kJ_mol_K": cv,
            "Cp_kJ_mol_K": cp,
            "HOMO_eV (global)": homo,
            "LUMO_eV (global)": round(homo + gap, 5),
            "HOMO_LUMO_gap_eV": gap,
            **orb,
            "dipole_moment_D": float(find(r"\| dipole moment \| =\s+\S+ a\.u\. =\s+(\S+) debye", scf, -1)),
            "static_polarisability_iso_au": float(find(r"1/3\*trace:\s+(\S+)", egrad)),
            "static_polarisability_aniso_au": float(find(r"Anisotropy:\s+(\S+)", egrad)),
            "metal_charge_Mulliken_e": js["mull"],
            "metal_charge_Loewdin_e": js["loew"],
            "metal_spin_Mulliken": CU_SPIN[0] if metal == "Cu" else "-",
            "metal_spin_Loewdin": CU_SPIN[1] if metal == "Cu" else "-",
            "S2": float(find(r"<S\*S>\s+(\S+)", scf, -1)) if metal == "Cu" else "-",
            "lowest_stability_eigenvalue_singlet": STABILITY[metal][0],
            "lowest_stability_eigenvalue_triplet": STABILITY[metal][1],
            "lowest_vibrational_mode_cm-1": min(v[0] for v in freqs.values() if v[0] != 0),
            "Hessian": "analytical (aoforce)" if metal == "Ni" else "numerical (NumForce)",
        }
        assert pop  # population run must exist
        data[metal] = d
    keys = list(dict.fromkeys(k for m in ("Cu", "Ni", "Zn") for k in data[m]))
    return ["quantity"] + list(METALS), [[k] + [data[m].get(k, "-") for m in METALS] for k in keys]


def geometry_tables(root, labels):
    bonds, coords = [], []
    for metal, folder in METALS.items():
        el, xyz = labels.read_coord(root / folder / "hse06_m4_d3" / "coord")
        el = [e.capitalize() for e in el]
        coords += [[metal, i + 1, e] + [round(float(c), 6) for c in xyz[i]] for i, e in enumerate(el)]
        m = el.index(metal)
        dist = np.linalg.norm(xyz - xyz[m], axis=1)
        donors = sorted((i for i in range(len(el)) if el[i] in ("O", "N") and dist[i] < 2.4), key=lambda i: dist[i])
        assert len(donors) == 4, f"{metal}: {len(donors)} donors"
        name = lambda i: f"{el[i]}{i + 1}"
        bonds += [[metal, "distance_A", f"{metal}-{name(i)}", round(float(dist[i]), 4)] for i in donors]
        angles = []
        for a, i in enumerate(donors):
            for j in donors[a + 1:]:
                u, v = xyz[i] - xyz[m], xyz[j] - xyz[m]
                ang = float(np.degrees(np.arccos(u @ v / np.linalg.norm(u) / np.linalg.norm(v))))
                angles.append(ang)
                bonds.append([metal, "angle_deg", f"{name(i)}-{metal}-{name(j)}", round(ang, 2)])
        top = sorted(angles)[-2:]
        bonds.append([metal, "tau4 (0 square planar, 1 tetrahedral)", "", round((360 - sum(top)) / 141.0, 3)])
        for i in (k for k, e in enumerate(el) if e == "S"):
            bonds.append([metal, "distance_A (non-bonded)", f"{metal}...{name(i)}", round(float(dist[i]), 4)])
    return (["complex", "type", "atoms", "value"], bonds), (["complex", "atom", "element", "x_A", "y_A", "z_A"], coords)


def curve_table(path):
    lines = path.read_text().splitlines()
    header = lines[0].lstrip("# ").split()
    return header, [[float(x) for x in line.split()] for line in lines[1:] if line.strip()]


NOTES = [
    "Level: HSE06/def2-TZVP, D3(BJ), grid m4, TURBOMOLE V7.8.1, gas phase. Harmonic frequencies, not scaled.",
    "Raman: static polarisability derivatives (egrad), cross sections from intense for 514.5 nm excitation, 298.15 K.",
    "Ni Hessian is analytical (aoforce); Zn and Cu are numerical (NumForce). Ni aoforce and NumForce frequencies differ by 20-46 cm-1 (origin not established): Ni vibrational and thermal data are preliminary, and Ni vs Zn/Cu thermal comparisons mix methods.",
    "Ni restricted solution has a triplet instability (-0.0153); broken-symmetry UHF is lower by 0.99 mEh with no significant spin on Ni; the restricted solution was kept.",
    "Absolute energies of complexes with different metals are not comparable.",
    "UV-vis: 30 TD-DFT roots, so the window ends at 283 nm (Ni), 256 nm (Zn), 335 nm (Cu). Vibrational mode character is the dominant kinetic-energy share, not a PED.",
    "Metal charges depend strongly on the partition scheme. Bader charges are not reported (cube resolution not reliable).",
]


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--root", type=Path, default=Path("."), help="metal_complexes folder (default: .)")
    p.add_argument("--output", type=Path, default=Path("results_tables"), help="output folder")
    p.add_argument("--plot-scripts", type=Path, default=Path.home() / ".claude/skills/turbo_plot/scripts")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    sys.path.insert(0, str(args.plot_scripts))
    import ir_mode_labels as labels

    root = args.root.resolve()
    bonds, coords = geometry_tables(root, labels)
    tables = {"Summary": summary_table(root), "Geometry": bonds, "Coordinates": coords}
    for metal, folder in METALS.items():
        tables[f"IR_Raman_{metal}"] = vib_table(root, metal, labels)
    for metal, folder in METALS.items():
        tables[f"UVvis_{metal}"] = uv_table(root / folder / "hse06_m4_d3" / "escf.out")
    for metal, folder in METALS.items():
        spectra = root / folder / "spectra"
        tables[f"PDOS_{metal}"] = curve_table(spectra / f"spectra_{metal.lower()}_pdos_elements_becke.dat")

    args.output.mkdir(exist_ok=True)
    book = Workbook()
    notes = book.active
    notes.title = "Notes"
    for line in NOTES:
        notes.append([line])
        notes.cell(notes.max_row, 1).alignment = Alignment(wrap_text=True, vertical="top")
    notes.column_dimensions["A"].width = 120
    for name, (header, rows) in tables.items():
        sheet = book.create_sheet(name)
        sheet.append(header)
        for row in rows:
            sheet.append(row)
        for i, title in enumerate(header):
            cell = sheet.cell(1, i + 1)
            cell.font = Font(bold=True)
            width = max(len(str(title)), *(len(str(r[i])) for r in rows))
            sheet.column_dimensions[cell.column_letter].width = min(width + 2, 50)
            if "A2_sr" in title:
                for r in range(2, len(rows) + 2):
                    sheet.cell(r, i + 1).number_format = "0.000E+00"
        sheet.freeze_panes = "B2"
        with open(args.output / f"{name}.csv", "w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(header)
            writer.writerows(rows)
    book.save(args.output / "metal_complexes_data.xlsx")
    print(f"wrote {len(tables)} tables to {args.output.resolve()}")


if __name__ == "__main__":
    main()
