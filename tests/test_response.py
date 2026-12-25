"""SOL 146: the way modes are read out of a motion, and what they say."""
import kick
import numpy as np
import pytest
import shake
from f06 import damping_ratio


def test_ring_modes_finds_modes_it_was_given():
    t = np.arange(0, 0.2, 5e-4)
    truth = [2 * np.pi * f * (-z / np.sqrt(1 - z * z) + 1j) for f, z in ((17.6, 0.32), (115.0, 0.036), (144.5, 0.055))]
    rng = np.random.default_rng(4)
    shape = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    y = np.real(shape @ np.exp(np.outer(truth, t)))
    found = kick.ring_modes(t, y, order=6)
    for p in truth:
        assert np.abs(found - p).min() < 1e-3 * abs(p)


def test_kicked_wing_rings_as_the_stability_solution_says():
    for v in kick.SPEEDS:
        for name, p in kick.identify(v).items():
            q = kick.predicted(name, v, kick.MACH[v])
            assert p.imag == pytest.approx(q.imag, rel=0.006)
            assert damping_ratio(p) == pytest.approx(damping_ratio(q), abs=0.0012)


def test_without_air_nothing_takes_energy_out():
    _, still, _ = shake.per_newton("fr80_noaero.f06.xz")
    _, air, _ = shake.per_newton("fr80_aero.f06.xz")
    assert np.abs(still.imag).max() == 0
    assert np.abs(air).max() == pytest.approx(19.4, abs=0.1)


def test_independent_solver_reproduces_the_shake_test():
    f, height, twist, dp = shake.independent()
    _, w, t = shake.per_newton("fr80_aero.f06.xz")
    assert np.abs(height - w).max() < 0.02 * np.abs(w).max() and np.abs(twist - t).max() < 0.04 * np.abs(t).max()
    _, ref = shake.pressures()
    for i in (17, 115, 144):
        assert np.linalg.norm(dp[i] - ref[i]) < 0.03 * np.linalg.norm(ref[i])
