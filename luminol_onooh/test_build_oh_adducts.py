import math

from build_oh_adducts import CO, add_oh, species_name


def benzene():
    atoms = []
    for k in range(6):
        a = math.radians(60 * k)
        atoms.append(("c", 1.39 * math.cos(a), 1.39 * math.sin(a), 0.0))
    for k in range(6):
        a = math.radians(60 * k)
        atoms.append(("h", 2.47 * math.cos(a), 2.47 * math.sin(a), 0.0))
    return atoms


def angle(a, b, c):
    u = [a[i] - b[i] for i in range(3)]
    v = [c[i] - b[i] for i in range(3)]
    return math.degrees(math.acos(sum(x * y for x, y in zip(u, v))
                                  / math.hypot(*u) / math.hypot(*v)))


def test_sp3_carbon():
    new = add_oh(benzene(), 0)
    c, h, o, ho = (new[i][1:] for i in (0, 6, 12, 13))
    assert math.dist(c, o) == __import__("pytest").approx(CO)
    assert math.dist(c, h) == __import__("pytest").approx(1.08, abs=1e-6)
    assert angle(h, c, o) == __import__("pytest").approx(109.4, abs=0.2)
    assert h[2] * o[2] < 0                      # opposite faces
    assert angle(c, o, ho) == __import__("pytest").approx(108, abs=0.5)


def test_names():
    assert species_name("lh2oh", "c5") == "lh2oh_c5_rad"
    assert species_name("lhoh", "c8") == "lhoh_c8_rad-"


def test_read_coord_with_natoms_header(tmp_path):
    from prepare_t3 import read_coord
    f = tmp_path / "coord"
    f.write_text("$coord  natoms=     1\n  0.0  0.0  0.0  o\n$end\n")
    assert [a[0] for a in read_coord(str(f))] == ["o"]
