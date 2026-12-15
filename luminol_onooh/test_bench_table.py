"""Tests for bench_table.py. Usage: python3 -m pytest test_bench_table.py"""
import pytest

import bench_table as bt


def test_parse_cc_takes_plain_t_not_t_star():
    text = ("*  Final CCSD(F12*)(T) energy    :   -75.6000000000  *\n"
            "*  Final CCSD(F12*)(T*) energy   :   -75.7000000000  *\n"
            "*  D1 diagnostic (CCSD)          :      0.0196       *\n"
            "ccsdf12 : all done\n")
    assert bt.parse_cc(text) == (-75.6, 0.0196)


def test_parse_cc_rejects_unfinished_output():
    with pytest.raises(ValueError):
        bt.parse_cc("Final CCSD(F12*)(T) energy : -1.0\n"
                    "D1 diagnostic (CCSD) : 0.01\n")


def test_reaction_energy_uses_stoichiometry():
    value = bt.reaction_energy({"hooh": -1.0, "oh_rad": -0.4},
                               ({"hooh": 1}, {"oh_rad": 2}))
    assert value == pytest.approx(0.2 * bt.HARTREE_KCAL)


def test_read_dft_energy_uses_last_cycle(tmp_path):
    path = tmp_path / "energy"
    path.write_text("$energy\n 1 -1.5 1.0 -2.5\n 2 -1.6 1.0 -2.6\n$end\n")
    assert bt.read_dft_energy(str(path)) == -1.6


def test_wall_seconds_adds_units():
    assert bt.wall_seconds("  total  wall-time :  1 minutes and 2 seconds\n") == 62


@pytest.mark.parametrize("name", list(bt.REACTIONS))
def test_reactions_are_balanced(name):
    formula = {"onooh_cc": "HNO3", "oh_rad": "OH", "no2_rad": "NO2",
               "hooh": "H2O2", "fh": "CH4N2O", "fh_rad": "CH3N2O",
               "h2o": "H2O", "hno2_trans": "HNO2", "hcoo-": "CHO2",
               "onoo-_cis": "NO3", "hcooh": "CH2O2"}
    import re

    def count(side):
        total = {}
        for species, n in side.items():
            for el, k in re.findall(r"([A-Z])(\d*)", formula[species]):
                total[el] = total.get(el, 0) + n * int(k or 1)
        return total

    reactants, products = bt.REACTIONS[name]
    assert count(reactants) == count(products)
