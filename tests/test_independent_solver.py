"""The independent solver, first against theory, then against Nastran."""
import divergence
import f06
import flutter
import numpy as np
import pytest
import wingplot as wp
from conftest import ROOT
from scipy.integrate import quad

from aeroml.vortex import theodorsen_cl
from flutterlab import dlm
from flutterlab.pk import Wing, crossings
from flutterlab.spline import plate_spline
from flutterlab.strip import StripWing, straight_sections
from wingfe import hexfe


@pytest.fixture(scope="module")
def wing():
    s, pts = wp.shapes(), wp.spline_points()
    return Wing(s["freq"], wp.medium()["xyz"][pts, :2], s["modes"][:, pts, 2].T)


def test_shape_functions():
    rng = np.random.default_rng(0)
    for x in rng.uniform(-1, 1, (20, 3)):
        val, der = hexfe.shape(x)
        assert val.sum() == pytest.approx(1) and np.allclose(der.sum(0), 0)
        assert np.allclose(val @ hexfe._NODES, x)
        for d in range(3):
            step = np.eye(3)[d] * 1e-6
            assert np.allclose((hexfe.shape(x + step)[0] - hexfe.shape(x - step)[0]) / 2e-6, der[:, d], atol=1e-7)


def test_bricks_pass_the_patch_test_and_know_their_weight():
    deck = hexfe.read_deck(ROOT / "nastran/mesh/wing_coarse.bdf")
    stiff, _, _, mass = hexfe.assemble(deck)
    x = deck["xyz"]
    for g in (np.zeros((3, 3)), np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 0]])):       # moving, turning
        rigid = x @ g.T + np.array([1.0, -2.0, 0.5])
        assert np.abs(stiff @ rigid.ravel()).max() < 1e-6 * abs(stiff).max()
    strain = np.array([[1e-3, 2e-4, 0], [2e-4, -5e-4, 1e-4], [0, 1e-4, 3e-4]])       # uniform stretching
    force = (stiff @ (x @ strain).ravel()).reshape(-1, 3)
    inside = ~np.isin(np.arange(len(x)), np.unique(np.concatenate([_outer(deck)])))
    assert inside.sum() > 100 and np.abs(force[inside]).max() < 1e-9 * np.abs(force).max() + 1e-9
    assert mass == pytest.approx(0.0310, rel=0.01)


def _outer(deck):
    quads = np.concatenate([deck["elements"][:, f] for f in wp._FACES])
    _, first, count = np.unique(np.sort(quads, 1), axis=0, return_index=True, return_counts=True)
    skin = quads[first[count == 1]]
    edges = {tuple(sorted(e)) for q in skin for e in zip(q, np.roll(q, -1))}
    pairs = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 5), (2, 6), (3, 7), (4, 5), (5, 6), (6, 7), (7, 4)]
    middle = [el[8 + i] for el in deck["elements"] for i, (a, b) in enumerate(pairs) if tuple(sorted((el[a], el[b]))) in edges]
    return np.concatenate([skin.ravel(), middle])


def test_independent_modes_on_the_coarse_mesh():
    freq, _, _ = hexfe.modes(hexfe.read_deck(ROOT / "nastran/mesh/wing_coarse.bdf"), 6)
    assert np.abs(freq / f06.modes("m0_modal_coarse.f06")[:6] - 1).max() < 0.02


def test_spline_is_exact_for_flat_motion_and_at_its_own_points():
    rng = np.random.default_rng(2)
    p, t = rng.uniform(0, 0.2, (60, 2)), rng.uniform(0, 0.2, (15, 2))
    height, slope = plate_spline(p, (1 + 3 * p[:, 0] - 2 * p[:, 1])[:, None], t)
    assert np.allclose(height[:, 0], 1 + 3 * t[:, 0] - 2 * t[:, 1]) and np.allclose(slope, 3)
    w = rng.normal(size=(60, 1))
    assert np.allclose(plate_spline(p, w, p)[0], w, atol=1e-7)


@pytest.mark.parametrize("u, k", [(-3.0, 0.3), (-0.5, 2.0), (0.0, 0.01), (0.4, 0.3), (2.5, 2.0)])
def test_kernel_integral(u, k):
    re = quad(lambda v: np.cos(k * v) / (1 + v * v) ** 1.5, u, 200, limit=2000)[0]
    im = -quad(lambda v: np.sin(k * v) / (1 + v * v) ** 1.5, u, 200, limit=2000)[0]
    assert abs(dlm._i1(np.array(u), np.array(k)) - complex(re, im)) < 2e-3


def test_the_mirror_is_a_wing_of_twice_the_span():
    half, full = dlm.Panel(0.05, 0.2, 6, 4), dlm.Panel(0.05, 0.4, 12, 4)
    rng = np.random.default_rng(3)
    slope = rng.normal(size=(24, 1))
    both = np.r_[slope.reshape(6, 4)[::-1].ravel(), slope[:, 0]][:, None]
    a = dlm.pressures(half, 0.3, 0.3, 0 * slope, slope)
    b = dlm.pressures(full, 0.3, 0.3, 0 * both, both, mirror=False)
    assert np.allclose(a, b[24:])


def test_a_very_long_wing_gives_two_dimensional_lift():
    long = dlm.Panel(1.0, 1000.0, 40, 8)
    steady = dlm.pressures(long, 1e-6, 0.0, np.zeros((320, 1)), -np.ones((320, 1))).real.mean()
    assert steady == pytest.approx(2 * np.pi, rel=0.003)
    wide = dlm.Panel(1.0, 40.0, 40, 8)
    for k in (0.2, 0.5):
        cl = dlm.pressures(wide, k, 0.0, -(wide.x_wash - 0.25)[:, None], -np.ones((320, 1))).reshape(40, 8)[0].mean()
        assert abs(cl - theodorsen_cl(k)) / abs(theodorsen_cl(k)) < 0.05


def test_independent_aerodynamics_find_the_same_flutter(wing):
    v = np.arange(80, 160.1, 2.5)
    found = crossings(v, wing.roots(v, lambda s: s / 340.3))
    for (_, kind, speed, f), ref in zip(found, flutter.points(), strict=True):
        assert kind == ref["kind"]
        assert speed == pytest.approx(ref["V"], rel=0.01) and f == pytest.approx(ref["f"], rel=0.005)


def test_damping_is_the_energy_balance(wing):
    v = np.array([95.0, 110.0])
    p, vec = wing.roots(v, 0.30, vectors=True)
    for speed, root, u in zip(v, p[:, 1], vec[:, 1]):
        dcp = wing.box_pressures(root.imag * wing.b / speed, 0.30) @ u
        work = 0.5 * 1.225 * speed ** 2 * wing.panel.area * np.sum(np.imag(np.conj(wing.h_load @ u) * dcp))
        assert work / (root.imag ** 2 * np.vdot(u, u).real) == pytest.approx(2 * root.real / root.imag, abs=5e-4)


def test_an_arched_section_lifts_at_mid_chord():
    long = dlm.Panel(1.0, 1000.0, 40, 8)                  # z = 0.04 x (1 - x): 1 % camber, no incidence
    dcp = dlm.pressures(long, 1e-6, 0.0, np.zeros((320, 1)), 0.04 * (1 - 2 * long.x_wash)[:, None]).real.reshape(40, 8)[0]
    assert dcp.mean() == pytest.approx(4 * np.pi * 0.01, rel=0.01)
    assert (dcp * long.x_load[:8]).sum() / dcp.sum() == pytest.approx(0.5, abs=0.01)


def test_material_without_poissons_effect_keeps_its_stiffness():
    normal, soft = hexfe.material(2.0e9, 0.35), np.linalg.inv(hexfe.material(2.0e9, 0.35, 0.0))
    lam, mu = 2.0e9 * 0.35 / (1.35 * 0.3), 2.0e9 / 2.7
    assert np.allclose(normal[:3, :3], lam + 2 * mu * np.eye(3)) and np.allclose(normal[3:, 3:], mu * np.eye(3))
    assert np.allclose(soft, np.diag([1 / 2.0e9] * 3 + [1 / mu] * 3), atol=1e-15)


def test_nastrans_sections_arch_by_poissons_ratio():
    middle = [ratio for y, ratio in divergence.arching() if 60 < y < 130]
    assert len(middle) > 5 and np.allclose(middle, -0.35, atol=0.004)


def test_where_the_wing_twists_about():
    deck = hexfe.read_deck(ROOT / "nastran/mesh/wing_coarse.bdf")
    corners = np.unique(deck["elements"][:, :8])
    tip = corners[(abs(deck["xyz"][corners, 2]) < 1e-9) & np.isclose(deck["xyz"][corners, 1], 0.20)]
    x, turn = deck["xyz"][tip, 0], []
    at = tip[[np.argmin(abs(x - 0.01)), np.argmin(abs(x - 0.03))]]
    for node in at:                                       # one newton up, ahead of the axis and behind it
        force = np.zeros_like(deck["xyz"])
        force[node, 2] = 1.0
        turn.append(-np.polyfit(x, hexfe.static(deck, force)[tip, 2], 1)[0])
    a, b = deck["xyz"][at, 0] / 0.05
    assert turn[0] > 0 > turn[1]
    assert a + (b - a) * turn[0] / (turn[0] - turn[1]) == pytest.approx(divergence.twist_axis(), abs=0.015)


def test_straight_sections_diverge_and_the_real_wing_does_not(wing):
    assert not any(wing.divergence(mach) for mach in divergence.MACHS)
    freq, xy, w = divergence.nastran_modes()
    assert divergence.divergence_speed(Wing(freq, xy, straight_sections(xy, w, 0.025)[3])) == pytest.approx(159, abs=2)
    strip = np.sqrt(2 * StripWing(freq, xy, w).divergence(0.0)[0] / 1.225)
    assert strip == pytest.approx(divergence.by_hand(), rel=0.03)


def test_without_poissons_effect_the_wing_would_diverge():
    assert divergence.divergence_speed(divergence.nylon_with(0.0)) == pytest.approx(163, abs=2)
    real = divergence.nylon_with(None)
    assert not any(real.divergence(mach) for mach in divergence.MACHS)


def test_straight_sections_flutter_all_the_same():
    freq, xy, w = divergence.nastran_modes()
    v = np.arange(80, 120.1, 2.5)
    rigid = Wing(freq, xy, straight_sections(xy, w, 0.025)[3])
    first = crossings(v, rigid.roots(v, lambda s: s / 340.3))[0]
    assert first[1] == "flutter" and first[2] == pytest.approx(99, abs=1)


def test_the_textbook_estimate_misses_the_first_flutter():
    s, pts = wp.shapes(), wp.spline_points()
    xy, v = wp.medium()["xyz"][pts, :2], np.arange(20, 150, 2.0)
    first = crossings(v, StripWing(s["freq"][[0, 2]], xy, s["modes"][[0, 2]][:, pts, 2].T).roots(v, 0.0))[0]
    assert first[2] > 115 and first[3] == pytest.approx(76, abs=1.5)
