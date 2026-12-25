"""A small doublet-lattice method for a flat rectangular wing standing on a wall.

This is the aerodynamic theory behind Nastran's CAERO1 panel, written out from the papers
(Albano and Rodden 1969; Rodden, Giesing and Kalman 1972) so that the flutter speed can be checked
without Nastran. It is restricted to what this wing needs, which keeps it short: one flat unswept
rectangular panel, and a mirror image in the plane y = 0.

The panel is cut into boxes. Each box carries a line of pressure doublets along its own 1/4-chord,
and the flow must follow the surface at its 3/4-chord point:

    w = D dCp          w    normalwash at the 3/4-chord points, divided by the airspeed
                       dCp  pressure difference (lower minus upper) on each box, over q
                       D    influence matrix, for one Mach number and one reduced frequency

For a surface moving as h(x, y) exp(i omega t), positive up, the normalwash is

    w = dh/dx + i omega h / U

Reduced frequency throughout the project:  k = omega b / U,  with b the semi-chord.
"""
from dataclasses import dataclass

import numpy as np

# Laschka's 11-term fit of 1 - u / sqrt(1 + u^2) by decaying exponentials, for u >= 0
_LASCHKA = np.array([0.24186198, -2.7918027, 24.991079, -111.59196, 271.43549, -305.75288,
                     -41.183630, 545.98537, -644.78155, 328.72755, -64.279511])
_C = 0.372


@dataclass
class Panel:
    """A rectangular panel of nspan x nchord equal boxes, ordered like Nastran: chordwise first."""
    chord: float
    span: float
    nspan: int = 10
    nchord: int = 8

    def __post_init__(self):
        self.dx = self.chord / self.nchord
        self.dy = self.span / self.nspan
        i, j = np.meshgrid(np.arange(self.nchord), np.arange(self.nspan))
        i, j = i.ravel(), j.ravel()
        self.y = (j + 0.5) * self.dy                      # mid-span of each box
        self.x_load = (i + 0.25) * self.dx                # doublet line: where the load acts
        self.x_wash = (i + 0.75) * self.dx                # where the flow must follow the surface
        self.area = self.dx * self.dy


def _i1(u, k):
    """Integral of exp(-i k v) / (1 + v^2)^(3/2) for v from u to infinity."""
    n = np.arange(1, 12)

    def positive(v, kk):
        e = np.exp(-n * _C * v[..., None])
        i0 = np.sum(_LASCHKA * e * (n * _C - 1j * kk[..., None]) / ((n * _C) ** 2 + kk[..., None] ** 2), axis=-1)
        return np.exp(-1j * kk * v) * (1 - v / np.sqrt(1 + v * v) - 1j * kk * i0)

    pos = positive(np.abs(u), k)
    zero = positive(np.zeros_like(u), k)
    neg = 2 * zero.real - pos.real + 1j * pos.imag        # the integrand's symmetry covers u < 0
    return np.where(u >= 0, pos, neg)


def _kernel(x0, y0, k_over_b, mach):
    """Numerator of the planar kernel function: K = numerator / y0^2."""
    beta2 = 1 - mach ** 2
    r = np.maximum(np.abs(y0), 1e-12)
    big_r = np.sqrt(x0 ** 2 + beta2 * r ** 2)
    u = (mach * big_r - x0) / (beta2 * r)
    kr = k_over_b * r
    k1 = _i1(u, kr) + mach * r / big_r * np.exp(-1j * kr * u) / np.sqrt(1 + u * u)
    return np.exp(-1j * k_over_b * x0) * k1


def influence(panel, k, mach, mirror=True):
    """The matrix D for reduced frequency k (on the semi-chord) and Mach number.

    The steady part is integrated exactly along each doublet line. The unsteady remainder is fitted
    with a parabola through the two ends and the middle of the line, and that is integrated exactly.

    On a regular panel two boxes influence each other only through their relative position, so the
    integrals are done once per position. The mirror image is one more row of positions.
    """
    k_over_b = k / (0.5 * panel.chord)
    beta2 = 1 - mach ** 2
    ns, nc, e = panel.nspan, panel.nchord, 0.5 * panel.dy
    x0 = (np.arange(1 - nc, nc)[:, None] + 0.5) * panel.dx     # 3/4-chord point minus doublet line
    y0 = np.arange(1 - ns, 2 * ns)[None, :] * panel.dy         # to the middle of the sending line

    def edge(s):                                          # steady: antiderivative of (1 + x0/R) / s^2
        return (1 + np.sqrt(x0 ** 2 + beta2 * s ** 2) / x0) / s
    steady = edge(y0 - e) - edge(y0 + e)

    def rest(eta):                                        # unsteady numerator minus the steady one
        s = y0 - eta
        return _kernel(x0, s, k_over_b, mach) - (1 + x0 / np.sqrt(x0 ** 2 + beta2 * s ** 2))
    left, mid, right = rest(-e), rest(0.0), rest(e)
    a = (left - 2 * mid + right) / (2 * e * e)
    b = (right - left) / (2 * e)
    wave = (2 * e * a + (y0 ** 2 * a + y0 * b + mid) * (1 / (y0 - e) - 1 / (y0 + e))
            + (0.5 * b + y0 * a) * np.log(((y0 - e) / (y0 + e)) ** 2))
    table = panel.dx / (8 * np.pi) * (steady + wave)

    i, j = np.tile(np.arange(nc), ns), np.repeat(np.arange(ns), nc)
    row = i[:, None] - i[None, :] + nc - 1
    direct = table[row, j[:, None] - j[None, :] + ns - 1]
    return direct + table[row, j[:, None] + j[None, :] + ns] if mirror else direct


def pressures(panel, k, mach, h_wash, slope_wash, mirror=True):
    """Complex dCp on every box for surface motions given at the 3/4-chord points.

    h_wash, slope_wash: (boxes, motions) deflection [m] and chordwise slope dh/dx.
    """
    k_over_b = k / (0.5 * panel.chord)
    return np.linalg.solve(influence(panel, k, mach, mirror), slope_wash + 1j * k_over_b * h_wash)
