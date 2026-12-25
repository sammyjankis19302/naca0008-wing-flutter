"""NACA 00xx section: shape and the properties beam theory needs."""
import numpy as np


def half_thickness(x, t=0.08):
    """Half thickness over chord at x = 0..1, for thickness ratio t. The last coefficient closes the
    trailing edge (-0.1036 instead of the older -0.1015)."""
    x = np.asarray(x, float)
    return 5 * t * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x ** 2 + 0.2843 * x ** 3 - 0.1036 * x ** 4)


def section(chord=0.05, t=0.08, n=4001):
    """Properties of the solid section: area, centroid, second moment about the chord line and the
    torsion constant.

    The torsion constant uses the thin-section formula J = (1/3) * integral of thickness^3 dx, which
    is good for a section this slender (for a solid ellipse of the same ratio it is within 1 %).
    """
    x = 0.5 * (1 - np.cos(np.linspace(0, np.pi, n)))
    th = 2 * half_thickness(x, t) * chord
    s = x * chord

    def integral(f):
        return float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(s)))
    area = integral(th)
    return {"A": area, "x_cg": integral(th * s) / area, "I": integral(th ** 3) / 12, "J": integral(th ** 3) / 3}


def beam_frequencies(span=0.20, E=2.0e9, nu=0.35, rho=1140.0, chord=0.05, t=0.08):
    """First bending, second bending and first torsion [Hz] of a uniform clamped-free beam.

    Bending:  f = (beta L)^2 / (2 pi L^2) * sqrt(E I / rho A)     beta L = 1.8751, 4.6941
    Torsion:  f = 1 / (4 L) * sqrt(G J / I_polar)                 I_polar per length, about the centroid
    """
    s = section(chord, t)
    x = 0.5 * (1 - np.cos(np.linspace(0, np.pi, 4001)))
    th = 2 * half_thickness(x, t) * chord
    arm = th * (x * chord - s["x_cg"]) ** 2
    polar = rho * (float(np.sum(0.5 * (arm[1:] + arm[:-1]) * np.diff(x * chord))) + s["I"])
    wave = np.sqrt(E * s["I"] / (rho * s["A"]))
    bend = [b ** 2 / (2 * np.pi * span ** 2) * wave for b in (1.8751, 4.6941)]
    return bend[0], bend[1], np.sqrt(E / (2 * (1 + nu)) * s["J"] / polar) / (4 * span)
