import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from setup_reaction_template import add_radsize, check_composite, check_electrons, patch_control

BASE = ("$title\n$coord    file=coord\n$scfiterlimit       30\n$scfconv        7\n"
        "$maxcor    2500 MiB  per_core\n$ricore      500\n$dft\n   functional pbe0\n"
        "   gridsize   m4\n$rij\n$end\n")


def test_patch_adds_cosmo_gcm():
    out = patch_control(BASE, cosmo=True)
    assert "$cosmo\n   solvent=water\n   gauss\n" in out
    assert out.index("$cosmo") < out.index("$end")


def test_patch_no_cosmo():
    assert "$cosmo" not in patch_control(BASE, cosmo=False)


def test_patch_sets_limits():
    out = patch_control(BASE, cosmo=True)
    assert "$scfiterlimit 1500" in out
    assert "$maxcor 500 MiB per_core" in out
    assert "$ricore 4000" in out
    assert "2500 MiB" not in out
    assert out.count("$scfiterlimit") == 1 and out.count("$maxcor") == 1


def test_patch_statpt_tight():
    out = patch_control(BASE, cosmo=True)
    for kw in ("threchange   1.0d-7", "thrmaxgrad   5.0d-4", "thrrmsgrad   2.0d-4",
               "thrmaxdispl  5.0d-4", "thrrmsdispl  2.0d-4"):
        assert kw in out
    assert "itrvec" not in out


def test_patch_itrvec():
    out = patch_control(BASE, cosmo=True, itrvec=3)
    block = out[out.index("$statpt"):]
    assert "itrvec 3" in block and "hssupdate powell" in block


def test_patch_idempotent():
    once = patch_control(BASE, cosmo=True, itrvec=2)
    assert patch_control(once, cosmo=True, itrvec=2) == once


def test_patch_keeps_single_end():
    out = patch_control(patch_control(BASE, cosmo=True), cosmo=True)
    assert out.count("$end") == 1 and out.rstrip().endswith("$end")


def test_patch_denconv():
    out = patch_control(BASE + "$denconv 1d-5\n", cosmo=False)
    assert "$denconv 1d-7" in out and out.count("$denconv") == 1


def test_radsize_added_once_for_r2scan():
    ctl = "$dft\n    functional   r2scan-3c\n    gridsize   m4\n$rij\n$end\n"
    out = add_radsize(add_radsize(ctl, 8), 8)
    assert out.count("radsize") == 1
    assert "$dft\n   radsize   8\n    functional" in out


def test_composite_r2scan3c_requires_own_basis_and_no_d3():
    check_composite("r2scan-3c", "def2-mTZVPP", "none")
    check_composite("pbe0", "def2-TZVP", "d3bj")
    for basis, disp in (("def2-TZVP", "none"), ("def2-mTZVPP", "d3bj")):
        try:
            check_composite("r2scan-3c", basis, disp)
        except ValueError:
            continue
        raise AssertionError((basis, disp))


def test_check_electrons_catches_ignored_charge():
    coord = "$coord\n 0.0 0.0 0.0 o\n 0.0 0.0 1.8 h\n$end\n"
    anion = "$closed shells\n a       1-5                                    ( 2 )\n$end\n"
    radical = ("$uhf\n$alpha shells\n a       1-5        ( 1 )\n"
               "$beta shells\n a       1-4        ( 1 )\n$end\n")
    assert check_electrons(anion, coord, -1) == 10
    assert check_electrons(radical, coord, 0) == 9
    try:
        check_electrons(radical, coord, -1)
    except ValueError:
        return
    raise AssertionError("neutral occupation accepted for an anion")


def test_custom_epsilon_replaces_solvent_water():
    out = patch_control(BASE, cosmo=True, epsilon=80.4)
    assert "epsilon=80.4" in out and "refind=1.3334" in out and "gauss" in out
    assert "solvent=water" not in out
    assert "solvent=water" in patch_control(BASE, cosmo=True)


def test_check_electrons_skips_ecp_and_unknown_elements(capsys):
    from setup_reaction_template import check_electrons
    control = "$closed shells\n a  1-5  ( 2 )\n$end\n"
    check_electrons(control + "$ecp\n", "$coord\n 0 0 0 o\n 0 0 1 h\n$end\n", 0)  # no raise
    check_electrons(control, "$coord\n 0 0 0 pd\n$end\n", 0)  # unknown element: warn, no raise
    assert "guard skipped" in capsys.readouterr().out


def test_check_electrons_covers_3d_metals():
    from setup_reaction_template import ATOMIC_NUMBER
    assert ATOMIC_NUMBER["ni"] == 28 and ATOMIC_NUMBER["cu"] == 29 and ATOMIC_NUMBER["zn"] == 30
