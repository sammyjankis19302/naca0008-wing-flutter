"""The trained networks. Only numpy is needed to use them.

A network here is a short chain of matrix products with a tanh between them. The weights are stored as
plain arrays in data/networks/, so nothing depends on the version of the library that trained them.

    SteadyModel     section, incidence, Mach number     ->  Cp at 60 stations on each side
    UnsteadyModel   reduced frequency, motion           ->  complex dCp at 40 stations

Each comes in two kinds. "field" predicts every pressure directly. "rom" (reduced-order model) predicts
only the amplitudes of a few pressure shapes, found beforehand by proper orthogonal decomposition (POD).
"""
from pathlib import Path

import numpy as np

from . import sections

FOLDER = Path(__file__).resolve().parent.parent / "data" / "networks"


class Net:
    """Scaled inputs -> layers with tanh -> scaled outputs, or amplitudes of the stored POD shapes."""

    def __init__(self, name):
        with np.load(FOLDER / f"{name}.npz") as f:
            self.w = {k: f[k] for k in f.files}
        self.depth = sum(k[0] == "W" for k in self.w)

    def __call__(self, x):
        w = self.w
        a = (np.atleast_2d(x) - w["x_mean"]) / w["x_scale"]
        for i in range(self.depth):
            a = a @ w[f"W{i}"] + w[f"b{i}"]
            if i < self.depth - 1:
                a = np.tanh(a)
        if "modes" in w:
            return w["mean"] + (a * w["a_scale"]) @ w["modes"]
        return a * w["y_scale"] + w["y_mean"]

    @property
    def size(self):
        """Number of trained weights."""
        return int(sum(self.w[f"W{i}"].size + self.w[f"b{i}"].size for i in range(self.depth)))


class SteadyModel:
    x = sections.stations()

    def __init__(self, kind="field"):
        self.net = Net(f"steady_{kind}")

    def predict(self, m, p, t, alpha_deg, mach):
        """(Cp upper, Cp lower) at the stations self.x."""
        cp = self.net([[m, p, t, alpha_deg, mach]])[0]
        return cp[:60], cp[60:]


def growth(k, n):
    """How the pressures are known to grow with k: about 1 + k when pitching, k (1 + k) when heaving.

    This is divided out before training, so the network only has to learn shapes of order one.
    """
    k = np.atleast_1d(k)[:, None]
    return np.hstack([np.repeat(1 + k, 2 * n, axis=1), np.repeat(k * (1 + k), 2 * n, axis=1)])


class UnsteadyModel:
    def __init__(self, kind="field"):
        self.net = Net(f"unsteady_{kind}")
        self.x = self.net.w["x_st"]

    def predict(self, k, motion="pitch", x_axis=0.25):
        """Complex dCp per radian of pitch about x_axis, or per chord of heave.

        The network knows two motions only: pitch about the quarter chord, and heave. Pitching about any
        other axis is the two added together, exactly, because the small-motion problem is linear.
        """
        n = len(self.x)
        out = self.net(np.log(np.atleast_1d(k))[:, None]) * growth(k, n)
        pitch, heave = out[:, :n] + 1j * out[:, n:2 * n], out[:, 2 * n:3 * n] + 1j * out[:, 3 * n:]
        return heave if motion == "heave" else pitch + (x_axis - 0.25) * heave

    def lift(self, dcp):
        return dcp.sum(-1) / len(self.x)
