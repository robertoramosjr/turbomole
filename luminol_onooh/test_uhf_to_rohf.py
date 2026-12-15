"""Tests for uhf_to_rohf.py. Usage: python3 -m pytest test_uhf_to_rohf.py"""
from uhf_to_rohf import rohf_control

CONTROL = """$title
$uhfmo_alpha    file=alpha
$uhfmo_beta    file=beta
$uhf
$alpha shells
 a       1-16                                   ( 1 )
$beta shells
 a       1-15                                   ( 1 )
$scfconv 9
$ssquare from dscf
          0.871 (not to be modified here)
$end
"""


def test_doublet_occupation():
    text = rohf_control(CONTROL)
    assert "$uhf" not in text and "$alpha" not in text and "$ssquare" not in text
    assert "1-15      ( 2 )" in text
    assert "a       16      ( 1 )" in text
    assert "a = 1  b = 2" in text
    assert text.count("$end") == 1 and "$scfconv 9" in text
