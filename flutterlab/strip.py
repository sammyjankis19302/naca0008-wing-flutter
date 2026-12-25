"""Strip theory: the textbook estimate of flutter, for comparison with the full calculation.

Every slice of the wing is treated as if it were part of an endless wing, with Theodorsen's unsteady
lift and moment (1935). It needs nothing but the mode shapes, but it knows nothing of the wing tip,
where the pressure leaks round and the lift falls to zero.
"""
import numpy as np
from scipy.special import hankel2

from .pk import K_LIST, Wing


def straight_sections(points, shapes, middle):
    """The same motion with every slice of the wing kept rigid: it moves and turns, but does not arch.

    Returns the span stations y, the height h at x = middle and the nose-up twist alpha of every slice (best
    straight line through its points), and the straightened motion at the points themselves.
    """
    stations = np.unique(np.round(points[:, 1], 6))
    h, alpha, straight = [], [], np.zeros_like(shapes)
    for y in stations:
        here = np.isclose(points[:, 1], y, atol=1e-6)
        line = np.c_[np.ones(here.sum()), middle - points[here, 0]]
        fit = np.linalg.lstsq(line, shapes[here], rcond=None)[0]
        h.append(fit[0])
        alpha.append(fit[1])
        straight[here] = line @ fit
    return stations, np.array(h), np.array(alpha), straight


class StripWing(Wing):
    """Same modes and same p-k solution as Wing, with strip theory in place of the doublet lattice."""

    def __init__(self, freq, points, shapes, chord=0.05, span=0.20, rho=1.225):
        self.freq, self.rho, self.b = np.asarray(freq, float), rho, chord / 2
        self.y, self.h, self.alpha, _ = straight_sections(points, shapes, self.b)

    def modal_forces(self, mach=0.0, k_list=K_LIST):
        """Q(k). Incompressible: strip theory has no Mach number here, so mach is ignored."""
        b = self.b
        weight = np.gradient(self.y)
        weight[[0, -1]] *= 0.5

        def forces(k):
            k = max(float(k), 1e-4)
            c = hankel2(1, k) / (hankel2(1, k) + 1j * hankel2(0, k))
            s = 1j * k / b                                # d/dt divided by the airspeed
            down = -self.h                                # Theodorsen counts heave positive downwards
            wash = s * down + self.alpha + 0.5 * b * s * self.alpha
            # lift and nose-up moment about mid-chord, per unit span and per unit 2 q
            lift = np.pi * b ** 2 * (s * s * down + s * self.alpha) + 2 * np.pi * b * c * wash
            moment = np.pi * b ** 2 * (-0.5 * b * s * self.alpha - b * b / 8 * s * s * self.alpha) + np.pi * b * b * c * wash
            return 2 * ((self.h * weight[:, None]).T @ lift + (self.alpha * weight[:, None]).T @ moment)
        return forces
