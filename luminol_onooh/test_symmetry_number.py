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


def _random_rot(rng):
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    return q if np.linalg.det(q) > 0 else -q


def _noisy(els, X, noise, seed):
    rng = np.random.default_rng(seed)
    return els, X @ _random_rot(rng).T + rng.normal(scale=noise, size=X.shape)


def test_robust_to_rotation_and_noise():
    h2o = (["o", "h", "h"], np.array([[0, 0, 0.12], [0, 0.76, -0.47], [0, -0.76, -0.47]]))
    r = 1.29
    co3 = (["c", "o", "o", "o"], np.array([[0, 0, 0]] + [[r * np.cos(a), r * np.sin(a), 0] for a in (0, 2.0944, 4.18879)]))
    nh3 = (["n", "h", "h", "h"], np.array([[0, 0, 0.1]] + [[0.94 * np.cos(a), 0.94 * np.sin(a), -0.3] for a in (0, 2.0944, 4.18879)]))
    for (els, X), noise, want in ((h2o, 1e-3, 2), (h2o, 0.01, 2), (co3, 1e-3, 6), (nh3, 5e-3, 3)):
        for seed in range(40):
            assert symmetry_number(*_noisy(els, X, noise, seed)) == want, (els, noise, seed)


def test_slightly_bent_co2_is_not_absurd():
    X = np.array([[0, 0, 0], [1.16, 0.004, 0], [-1.16, 0.004, 0]])
    assert symmetry_number(["c", "o", "o"], X) in (1, 2)
