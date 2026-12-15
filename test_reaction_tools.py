import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from marcus_et import lambda_inner_4pt, lambda_outer, marcus_barrier
from qrrho_correction import qrrho_correction
from reaction_free_energy import (check_balance, dG_eff, fractions, k_obs,
                                  parse_formula, parse_side, species_G)

SP = {"lh-": {"formula": "C8H6N3O2", "charge": -1}, "lh2": {"formula": "C8H7N3O2", "charge": 0},
      "onooh": {"formula": "HNO3", "charge": 0}, "onoo-": {"formula": "NO3", "charge": -1},
      "l": {"formula": "C8H5N3O2", "charge": 0}, "no2-": {"formula": "NO2", "charge": -1},
      "h2o": {"formula": "H2O", "charge": 0}}


def test_qrrho_correction_values():
    assert qrrho_correction([10.0]) == pytest.approx(0.856, abs=0.002)
    assert qrrho_correction([100.0]) == pytest.approx(0.0894, abs=0.001)
    assert qrrho_correction([1000.0]) == pytest.approx(0.0, abs=1e-3)
    assert qrrho_correction([10.0], method="truhlar") == pytest.approx(1.359, abs=0.002)


def test_qrrho_skips_imaginary():
    assert qrrho_correction([-500.0, 0.0, 1000.0]) == pytest.approx(0.0, abs=1e-3)


def test_parse_formula_and_side():
    assert parse_formula("C8H7N3O2") == {"C": 8, "H": 7, "N": 3, "O": 2}
    assert parse_side("2*h2o+no2-") == {"h2o": 2, "no2-": 1}


def test_unbalanced_reaction_raises():
    with pytest.raises(ValueError):
        check_balance({"lh-": 1, "onooh": 1}, {"l": 1, "no2-": 1}, SP)
    check_balance({"lh-": 1, "onooh": 1}, {"l": 1, "no2-": 1, "h2o": 1}, SP)


def test_charge_mismatch_raises():
    sp = dict(SP, x={"formula": "H2O", "charge": 1})
    with pytest.raises(ValueError):
        check_balance({"h2o": 1}, {"x": 1}, sp)


def test_water_standard_state():
    assert species_G(0, 0, 0, 1.0) == pytest.approx(1.902, abs=0.002)
    assert species_G(0, 0, 0, 55.34) - species_G(0, 0, 0, 1.0) == pytest.approx(2.378, abs=0.002)


def test_fraction_at_pka_is_half():
    assert fractions(6.8, [6.8]) == pytest.approx([0.5, 0.5])


def test_diprotic_fractions():
    assert fractions(7.4, [6.74, 15.1]) == pytest.approx([0.1795, 0.8205, 1.64e-8], rel=1e-2)


def _path(order=2):
    reactants = [([6.74, 15.1], 1), ([6.8], 0)][:order]
    return {"order": order, "dG_act": 12.0, "reactants": reactants}


def test_kobs_sums_microscopic_paths():
    one, two = [_path()], [_path(), _path()]
    assert k_obs(7.0, two) == pytest.approx(2 * k_obs(7.0, one))
    assert dG_eff(7.0, one) - dG_eff(7.0, two) == pytest.approx(0.411, abs=0.001)


def test_kobs_rejects_mixed_order():
    with pytest.raises(ValueError):
        k_obs(7.0, [_path(1), _path(2)])


def test_same_composition_pairs_share_reference():
    check_balance({"lh-": 1, "onooh": 1}, {"lh2": 1, "onoo-": 1}, SP)


def test_marcus():
    assert lambda_outer(3, 3, 6) == pytest.approx(30.44, abs=0.05)
    assert marcus_barrier(-10, 40) == pytest.approx(5.625)
    assert lambda_inner_4pt(-1.0, -0.99, -0.5, -0.48) == pytest.approx(0.03 * 627.5095)
