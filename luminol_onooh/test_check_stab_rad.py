"""Usage: python3 -m pytest test_check_stab_rad.py"""
from check_stab_rad import lowest_eigenvalue

T = "\n IRREP   Vector     Eigenvalue           Euclidean residual norm\n\n  a         1    2.5E-03D+00    4.1D-06\n\n\n\n"
T = T.replace("2.5E-03D+00", "2.526287764318079D-03")


def test_positive():
    assert abs(lowest_eigenvalue(T) - 2.526287764318079e-3) < 1e-12


def test_negative():
    assert lowest_eigenvalue(T.replace("2.526287764318079D-03", "-1.0D-02")) < 0
