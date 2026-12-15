"""Tests for prepare_t3.py. Usage: python3 -m pytest test_prepare_t3.py"""
import math

import prepare_t3 as p

# planar aniline-like fragment: C at origin, N along x, two H in the xy plane
PLANAR = [("c", 0.0, 0.0, 0.0), ("n", 1.38, 0.0, 0.0),
          ("h", 1.90, 0.85, 0.0), ("h", 1.90, -0.85, 0.0)]


def angle_sum(atoms, i=1):
    vecs = [p._sub(atoms[j][1:], atoms[i][1:]) for j in (0, 2, 3)]
    import itertools
    return sum(p._angle(u, v) for u, v in itertools.combinations(vecs, 2))


def test_planar_nh2_becomes_pyramidal():
    assert angle_sum(PLANAR) > 359.9
    new, changed = p.pyramidalize_nh2(PLANAR)
    assert changed == 1
    assert 345 < angle_sum(new) < 356


def test_already_pyramidal_is_untouched():
    pyr, _ = p.pyramidalize_nh2(PLANAR)
    again, changed = p.pyramidalize_nh2(pyr)
    assert changed == 0 and again == pyr


def test_n_h_bond_lengths_stay_reasonable():
    new, _ = p.pyramidalize_nh2(PLANAR)
    for j in (2, 3):
        assert 0.95 < math.dist(new[1][1:], new[j][1:]) < 1.10


def test_species_in_reactions_strips_stoichiometry(tmp_path):
    path = tmp_path / "r.csv"
    path.write_text("route,label,reactants,products\na,x,2*oh_rad+h2o,hooh\n")
    assert p.species_in_reactions(str(path)) == {"oh_rad", "h2o", "hooh"}
