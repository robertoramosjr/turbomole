"""Usage: python3 -m pytest test_symmetry_number.py"""
import numpy as np
from symmetry_number import symmetry_number


def test_h2o_is_2():
    X = np.array([[0, 0, 0.12], [0, 0.76, -0.47], [0, -0.76, -0.47]])
    assert symmetry_number(["o", "h", "h"], X) == 2


def test_co2_is_2_and_co_is_1():
    assert symmetry_number(["c", "o", "o"], np.array([[0, 0, 0], [0, 0, 1.16], [0, 0, -1.16]])) == 2
    assert symmetry_number(["c", "o"], np.array([[0, 0, 0], [0, 0, 1.13]])) == 1


def test_oh_minus_is_1():
    assert symmetry_number(["o", "h"], np.array([[0, 0, 0], [0, 0, 0.97]])) == 1


def test_carbonate_d3h_is_6():
    r = 1.29
    X = [[0, 0, 0]] + [[r * np.cos(a), r * np.sin(a), 0] for a in (0, 2.0944, 4.18879)]
    assert symmetry_number(["c", "o", "o", "o"], np.array(X)) == 6


def test_cs_bent_is_1():
    X = np.array([[0, 0, 0], [1.2, 0, 0], [-0.4, 1.0, 0]])
    assert symmetry_number(["n", "o", "o"], X) == 1
