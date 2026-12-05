"""The layout of lucifer.plot without the executable: a statistics file that holds a lattice
group alone, written here with one element of every class that LAYOUT_KIND names, is drawn
and held against the tables at the head of lucifer/plot.py. The tables themselves are held
to each other where matplotlib is not installed.

    python -m pytest python/tests -q
"""
import h5py
import numpy as np
import pytest

from lucifer import plot
from lucifer.stats import KNOWN_VERSIONS

# The classes of LAYOUT_KIND as Bmad's key_name spells them.
BMAD_SPELLING = (
    "Quadrupole", "SBend", "RBend", "RF_Bend", "HKicker", "VKicker", "Kicker", "GKicker",
    "Sextupole", "Octupole", "Multipole", "AB_multipole", "Thick_Multipole", "Solenoid",
    "Sol_Quad", "RFCavity", "Lcavity", "Crab_Cavity", "Wiggler", "Undulator", "Monitor",
    "Instrument", "RCollimator", "ECollimator")
AW, K1, ANGLE = 0.8, 2.0, 1e-3


def lattice_file(path, rows, with_angle=True):
    """A statistics file with the lattice group alone. A row is (class, length, is_fel, aw,
    k1, angle), and the elements follow one another from s = 0."""
    key, length, fel, aw, k1, angle = zip(*rows)
    s_end = np.cumsum(length)
    with h5py.File(path, "w") as h5:
        h5.attrs["file_format"] = "bmad-stats"
        h5.attrs["file_format_version"] = KNOWN_VERSIONS[-1]
        h5.create_group("coords")
        g = h5.create_group("lattice")
        g["key"] = np.array(key, dtype="S40")
        g["s_start"], g["s_end"] = s_end - np.array(length), s_end
        g["is_fel"] = np.array(fel, dtype=np.int8)
        g["aw"], g["k1"] = np.array(aw, dtype=float), np.array(k1, dtype=float)
        if with_angle:
            g["angle"] = np.array(angle, dtype=float)
    return path


def element(key, length=1.0):
    """One element of a class at the strength its kind is drawn from."""
    kind = plot.LAYOUT_KIND[key.lower()]
    return (key, length, 0, 0.0, K1 if kind == "quadrupole" else 0.0, ANGLE if kind == "dipole" else 0.0)


def draw(path):
    """The layout of a file: the figure, the axes of aw and the axes of k1."""
    plt = pytest.importorskip("matplotlib.pyplot")
    fig, ax = plt.subplots()
    plot.layout(path, ax)
    return fig, ax, [a for a in fig.axes if a is not ax][0]


def colors(ax):
    """The face color of each box on the axes, in the order drawn."""
    from matplotlib.colors import to_hex
    return [to_hex(p.get_facecolor()) for p in ax.patches]


def named(name):
    from matplotlib.colors import to_hex
    return to_hex(name)


def test_the_tables_name_one_another():
    kinds = set(plot.LAYOUT_COLORS)
    assert set(plot.LAYOUT_KIND.values()) <= kinds
    assert set(plot.LAYOUT_HEIGHT) <= kinds
    # A kind has a height of its own or is drawn from a strength of the file.
    assert kinds - set(plot.LAYOUT_HEIGHT) == {"undulator", "quadrupole", "dipole"}
    assert sorted(k.lower() for k in BMAD_SPELLING) == sorted(plot.LAYOUT_KIND)
    assert set(plot.BETA_COLORS) == {"x", "y"}


def test_every_class_is_drawn_in_the_color_of_its_kind(tmp_path):
    rows = [("Wiggler", 1.0, 1, AW, 0.0, 0.0), ("Drift", 1.0, 0, 0.0, 0.0, 0.0)]
    rows += [element(key) for key in BMAD_SPELLING]
    fig, ax, kax = draw(lattice_file(tmp_path / "all.stats.h5", rows))
    expect = ["undulator"] + [plot.LAYOUT_KIND[k.lower()] for k in BMAD_SPELLING]
    boxes = [k for k in expect if k not in ("quadrupole", "monitor")]
    assert colors(ax) == [named(plot.LAYOUT_COLORS[k]) for k in boxes]
    assert colors(kax) == [named(plot.LAYOUT_COLORS["quadrupole"])]
    assert all(p.get_alpha() == plot.LAYOUT_ALPHA for p in ax.patches + kax.patches)
    # A monitor is a line whatever its length, one for each of its two classes.
    assert len(ax.collections) == 2
    # The legend names each kind drawn that has no axis of its own, in the order drawn.
    shown = list(dict.fromkeys(k for k in expect if k not in ("undulator", "quadrupole")))
    labels = [t.get_text() for t in ax.get_legend().get_texts()]
    assert labels == ["bend" if k == "dipole" else k for k in shown]


def test_an_fel_element_is_an_undulator_whatever_its_class(tmp_path):
    rows = [("Undulator", 1.0, 1, AW, 0.0, 0.0), ("Wiggler", 1.0, 0, 0.0, 0.0, 0.0)]
    fig, ax, kax = draw(lattice_file(tmp_path / "u.stats.h5", rows))
    assert colors(ax) == [named(plot.LAYOUT_COLORS["undulator"]), named(plot.LAYOUT_COLORS["passive undulator"])]
    assert ax.patches[0].get_height() == AW
    assert [t.get_text() for t in ax.get_legend().get_texts()] == ["passive undulator"]


def test_a_bend_is_drawn_by_the_sign_and_the_size_of_its_angle(tmp_path):
    rows = [("Wiggler", 1.0, 1, AW, 0.0, 0.0),
            ("SBend", 1.0, 0, 0.0, 0.0, ANGLE), ("SBend", 1.0, 0, 0.0, 0.0, -ANGLE / 2),
            ("SBend", 1.0, 0, 0.0, 0.0, 0.0)]
    fig, ax, kax = draw(lattice_file(tmp_path / "b.stats.h5", rows))
    heights = [p.get_height() for p in ax.patches[1:]]
    assert heights == pytest.approx([plot.BEND_HEIGHT * AW, -plot.BEND_HEIGHT * AW / 2])
    # No quadrupole, so the axis of k1 is not drawn.
    assert not kax.get_visible()
    # A file written before the angle was recorded draws no bend and no legend.
    fig, ax, kax = draw(lattice_file(tmp_path / "old.stats.h5", rows, with_angle=False))
    assert len(ax.patches) == 1 and ax.get_legend() is None


def test_a_class_the_table_does_not_name_is_a_quadrupole_where_it_has_a_k1(tmp_path):
    rows = [("Wiggler", 1.0, 1, AW, 0.0, 0.0), ("Pipe", 1.0, 0, 0.0, -K1, 0.0), ("Pipe", 1.0, 0, 0.0, 0.0, 0.0)]
    fig, ax, kax = draw(lattice_file(tmp_path / "q.stats.h5", rows))
    assert kax.get_visible() and [p.get_height() for p in kax.patches] == [-K1]
    assert len(ax.patches) == 1 and ax.get_legend() is None


def test_an_element_of_no_length_is_a_line(tmp_path):
    rows = [("Wiggler", 1.0, 1, AW, 0.0, 0.0), ("HKicker", 0.0, 0, 0.0, 0.0, 0.0), ("Quadrupole", 0.0, 0, 0.0, K1, 0.0)]
    fig, ax, kax = draw(lattice_file(tmp_path / "z.stats.h5", rows))
    from matplotlib.colors import to_hex
    assert len(ax.patches) == 1 and len(kax.patches) == 0
    assert [to_hex(c) for line in ax.collections for c in line.get_colors()] == [named(plot.LAYOUT_COLORS["corrector"])]


def test_a_beta_function_takes_the_color_of_its_plane():
    plt = pytest.importorskip("matplotlib.pyplot")
    from matplotlib.colors import to_hex
    s, v = np.linspace(0.0, 1.0, 5), np.linspace(8.0, 18.0, 5)[:, None]
    series = [plot._Series("beta_x", "beta function", "x", "m", s, v, "mean", False),
              plot._Series("beta_y", "beta function", "y", "m", s, v[::-1], "mean", False),
              plot._Series("beam/bunch/twiss/beta[y]", "beta", "y", "m", s, v, "mean", False),
              plot._Series("beam_size_x", "rms beam size", "x", "m", s, v, "mean", False)]
    fig, ax = plt.subplots()
    plot._draw(ax, series, 0, 1.0, "linear", False, tex=False)
    drawn = [to_hex(line.get_color()) for line in ax.lines]
    assert drawn == [named(plot.BETA_COLORS["x"]), named(plot.BETA_COLORS["y"]), named(plot.BETA_COLORS["y"]),
                     to_hex(plot.COLORS[3])]
