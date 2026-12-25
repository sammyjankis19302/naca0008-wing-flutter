"""The two solvers behind the training data, and the networks trained on them."""
import network
import numpy as np
import pytest

from aeroml import networks, panel, sections, train, vortex


def test_panel_method():
    assert panel.solve(0, 0.4, 0.12, 0.0)["cl"] == pytest.approx(0, abs=1e-10)
    slope = (panel.solve(0, 0.4, 0.12, 4)["cl"] - panel.solve(0, 0.4, 0.12, -4)["cl"]) / np.radians(8)
    assert slope == pytest.approx(2 * np.pi * (1 + 0.77 * 0.12), rel=0.01)         # thin-section theory with thickness
    assert panel.solve(*sections.parse("2412"), 0)["cl"] == pytest.approx(0.255, abs=0.005)


def test_vortex_method_against_theodorsen():
    for motion in ("pitch", "heave"):
        for k in (0.05, 0.187, 0.3):
            exact = vortex.theodorsen_cl(k, motion)
            assert abs(vortex.harmonic(k, motion)["cl"] - exact) < 0.02 * abs(exact)


def test_stored_training_data_can_be_made_again():
    made, stored = train.steady_data(400, 7), np.load(train.TRAINING / "steady_test.npz")
    assert all(np.allclose(made[k], stored[k], atol=1e-9) for k in ("X", "Y", "cl"))


def test_no_test_case_was_in_the_training_set():
    a, b = (np.load(train.TRAINING / f"steady_{n}.npz")["X"] for n in ("train", "test"))
    assert min(np.abs(a - row).max(1).min() for row in b) > 1e-6


def test_scores():
    _, _, steady = network.steady_scores()
    unsteady = network.unsteady_scores()
    assert steady["field"]["cp_rmse"] < 0.010 and steady["rom"]["cp_rmse"] < 0.016
    assert unsteady["field"]["mean"] < 0.006 and unsteady["field"]["max"] < 0.013


def test_pitch_about_any_axis_is_pitch_plus_heave():
    truth = vortex.harmonic(0.3, "pitch", 0.7)["dcp"]
    parts = vortex.harmonic(0.3, "pitch", 0.25)["dcp"] + 0.45 * vortex.harmonic(0.3, "heave")["dcp"]
    assert np.allclose(truth, parts)
    m = networks.UnsteadyModel()
    assert np.allclose(m.predict(0.3, "pitch", 0.7), m.predict(0.3) + 0.45 * m.predict(0.3, "heave"))
