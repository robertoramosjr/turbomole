"""Usage: python3 -m pytest test_check_stab_rad.py"""
import pytest

from check_stab_rad import lowest_eigenvalue, warnings_in

T = "\n IRREP   Vector     Eigenvalue           Euclidean residual norm\n\n  a         1    2.526287764318079D-03    4.1D-06\n\n\n\n"


def test_positive():
    assert abs(lowest_eigenvalue(T) - 2.526287764318079e-3) < 1e-12


def test_negative():
    assert lowest_eigenvalue(T.replace("2.526287764318079D-03", "-1.0D-02")) < 0


def test_primed_irrep_labels_are_parsed():
    t = T.replace("  a         1", "  a'        1") + ""
    assert lowest_eigenvalue(t) > 0


def test_unparsable_row_raises():
    bad = T.replace("  a         1    2.526287764318079D-03", "  a         1    NaN")
    with pytest.raises(ValueError):
        lowest_eigenvalue(bad)


def test_warnings_detected():
    assert warnings_in("... WARNING! INSTABILITY DETECTED! ...")
    assert warnings_in("ritz2: A-B has negative eigenvalue")
    assert not warnings_in("all fine")
