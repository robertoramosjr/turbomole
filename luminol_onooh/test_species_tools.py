"""Tests for build_species.py, prepare_t1.py, check_t1.py (pure functions).
Usage: python3 -m pytest test_species_tools.py"""
import math

import pytest

import build_species as bs
from prepare_t1 import bonds, read_xyz
from check_t1 import last_energy, last_s2, read_coord

Z = {"H": 1, "C": 6, "N": 7, "O": 8}
ALL = {**bs.small_species(), **bs.luminol_species()}


@pytest.mark.parametrize("name", sorted(ALL))
def test_parity_matches_multiplicity(name):
    atoms, charge, mult = ALL[name]
    electrons = sum(Z[a[0]] for a in atoms) - charge
    assert (electrons % 2 == 0) == (mult % 2 == 1), f"{name}: {electrons} e- vs mult {mult}"


@pytest.mark.parametrize("name", sorted(ALL))
def test_no_overlapping_atoms(name):
    atoms = ALL[name][0]
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            assert math.dist(atoms[i][1:], atoms[j][1:]) > 0.7, f"{name}: atoms {i} {j}"


def test_formula_orders_c_h_first():
    assert bs.formula([("O", 0, 0, 0), ("H", 1, 0, 0), ("H", 2, 0, 0), ("C", 3, 0, 0)]) == "CH2O"


def test_luminol_formulas():
    assert bs.formula(ALL["lh2_n2n3"][0]) == "C8H7N3O2"
    assert bs.formula(ALL["lh-_n3"][0]) == "C8H6N3O2"
    assert bs.formula(ALL["lox_n2oh"][0]) == "C8H7N3O3"


def test_place_respects_bond_length_and_angle():
    p = bs.place([0, 0, 0], [1.4, 0, 0], [1.4, 1.0, 0], 1.0, 120.0, 0.0)
    assert math.dist(p, [0, 0, 0]) == pytest.approx(1.0, abs=1e-6)


def test_bonds_water():
    atoms = [("O", 0, 0, 0), ("H", 0.96, 0, 0), ("H", -0.24, 0.93, 0)]
    assert bonds(atoms) == {(0, 1), (0, 2)}


def test_read_xyz(tmp_path):
    f = tmp_path / "a.xyz"
    f.write_text("2\ncomment\nO 0 0 0\nH 0 0 0.97\n")
    assert read_xyz(str(f)) == [("O", 0.0, 0.0, 0.0), ("H", 0.0, 0.0, 0.97)]


def test_read_coord_converts_bohr(tmp_path):
    f = tmp_path / "coord"
    f.write_text("$coord\n 0.0 0.0 1.0 o\n$end\n")
    el, x, y, z = read_coord(str(f))[0]
    assert el == "O" and z == pytest.approx(0.529177, abs=1e-5)


def test_last_energy_and_s2(tmp_path):
    (tmp_path / "energy").write_text("$energy   SCF  SCFKIN  SCFPOT\n     1  -10.5  1.0  -11.5\n     2  -10.6  1.0  -11.6\n$end\n")
    (tmp_path / "job.last").write_text("<S*S>  0.7512\n <S*S>  0.7600\n")
    assert last_energy(str(tmp_path / "energy")) == -10.6
    assert last_s2(str(tmp_path)) == 0.76
    assert last_s2(str(tmp_path / "nada")) is None
