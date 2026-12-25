"""The decks in this repository are the ones Nastran ran, and the code here wrote their long lists."""
import expand
import numpy as np
import pytest
from conftest import ROOT

from aeroml import pressure_load
from wingfe import hexfe, mesh

MESHES = {"coarse": (12, 4, 12), "medium": (24, 4, 24), "fine": (32, 6, 40)}


def bulk(path):
    return [s.rstrip() for s in path.read_text().splitlines() if s.strip() and not s.startswith("$")]


@pytest.mark.parametrize("deck", expand.as_run())
def test_short_deck_expands_to_the_one_that_was_run(deck):
    assert expand.fingerprint(expand.expand(ROOT / "nastran" / deck)) == expand.as_run()[deck]


@pytest.mark.parametrize("name", MESHES)
def test_mesh_file_is_written_by_mesh_py(name):
    written = [s.rstrip() for s in mesh.cards(mesh.build(*MESHES[name])).splitlines()]
    assert written == bulk(ROOT / f"nastran/mesh/wing_{name}.bdf")


def test_spline_points_are_the_midplane_corners():
    wanted = mesh.card("SET1", [2] + mesh.build()["spline"]).splitlines()
    assert wanted == bulk(ROOT / "nastran/mesh/spline_points.bdf")


def test_pressure_cards_come_from_the_network():
    faces = pressure_load.skin(mesh.build())
    ours = [s.rstrip() for s in pressure_load.cards(faces, pressure_load.pressures(faces)).splitlines()]
    ran = [s for s in bulk(ROOT / "nastran/sol101_static/wing_pload_V40_a2.bdf") if s.startswith("PLOAD4")]
    assert len(ran) == 1152 and ours == ran


def test_patran_used_the_same_wing():
    ours, theirs = (hexfe.read_deck(ROOT / p) for p in ("nastran/mesh/wing_medium.bdf", "patran/flutter_gui.bdf"))
    assert np.array_equal(ours["ids"], theirs["ids"]) and np.array_equal(ours["xyz"], theirs["xyz"])
    assert np.array_equal(ours["elements"], theirs["elements"]) and np.array_equal(ours["fixed"], theirs["fixed"])
    assert all(ours[k] == theirs[k] for k in ("E", "nu", "rho"))


def test_reals_fit_the_field_and_keep_their_value():
    rng = np.random.default_rng(1)
    for x in np.r_[rng.normal(size=300) * 10.0 ** rng.integers(-8, 9, 300), 2.0e9, 0.35, 1140.0, -0.001999]:
        text = mesh.real(float(x))
        assert len(text) <= 8 and "." in text
        assert hexfe.number(text) == pytest.approx(x, rel=2e-3)
