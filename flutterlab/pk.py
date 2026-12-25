"""Flutter by the p-k method, and the wing's response to a shaking force, in modal coordinates.

With unit modal masses, the wing in the air stream obeys

    p^2 u + diag(omega^2) u = q Q(k) u + modal force

u: how much of each natural mode is present;  q: dynamic pressure;  Q: aerodynamic forces on the modes.
Q is only known for steady oscillation, that is for real reduced frequencies k. The p-k method uses it
for growing or decaying motion too, at k = Im(p) b / V, and repeats until k and p agree. That is exact
where flutter starts, because there the motion neither grows nor decays.
"""
import numpy as np
from scipy.interpolate import CubicSpline

from . import dlm
from .spline import plate_spline

# reduced frequencies at which the aerodynamics are computed: the list on the decks' MKAERO1 cards
K_LIST = np.array([0.001, 0.01, 0.03, 0.06, 0.1, 0.15, 0.2, 0.3, 0.45, 0.6, 0.8, 1.0, 1.4, 2.0, 3.0, 5.0])


class Wing:
    """Natural modes of the wing, splined to an aerodynamic panel."""

    def __init__(self, freq, points, shapes, chord=0.05, span=0.20, nspan=10, nchord=8, rho=1.225):
        """freq [Hz]; points (n, 2) in-plane positions; shapes (n, modes) deflection, unit modal mass."""
        self.freq, self.rho, self.b = np.asarray(freq, float), rho, chord / 2
        self.panel = dlm.Panel(chord, span, nspan, nchord)
        p = self.panel
        self.h_load, _ = plate_spline(points, shapes, np.c_[p.x_load, p.y])
        self.h_wash, self.s_wash = plate_spline(points, shapes, np.c_[p.x_wash, p.y])

    def box_pressures(self, k, mach):
        """dCp on every box for unit amplitude of every mode: (boxes, modes)."""
        return dlm.pressures(self.panel, k, mach, self.h_wash, self.s_wash)

    def modal_forces(self, mach, k_list=K_LIST):
        """Q(k) as a smooth function, at one Mach number."""
        table = [self.panel.area * self.h_load.T @ self.box_pressures(k, mach) for k in k_list]
        curve = CubicSpline(k_list, np.array(table), axis=0)
        return lambda k: curve(np.clip(k, k_list[0], k_list[-1]))

    def roots(self, speeds, mach, g_struct=0.0, vectors=False):
        """Eigenvalue p [rad/s] of every aeroelastic root at every speed, followed from mode to mode.

        mach is one number, or a function of speed (then the aerodynamics are matched at every speed).
        A root that stops oscillating, or can no longer be followed, is nan from there on.
        """
        n = self.freq.size
        w = 2 * np.pi * self.freq
        fixed = None if callable(mach) else self.modal_forces(mach)
        guess, out, vec = 1j * w, [], []
        for v in speeds:
            forces = fixed or self.modal_forces(mach(v))
            q, row, shapes = 0.5 * self.rho * v ** 2, [], []
            for old in guess:
                p = old
                if np.isnan(old):
                    row.append(old)
                    shapes.append(np.full(n, np.nan))
                    continue
                for step in range(100):
                    k = max(abs(p.imag) * self.b / v, 1e-3)
                    big_q = forces(k)
                    a = np.block([[np.zeros((n, n)), np.eye(n)],
                                  [q * big_q.real - np.diag(w ** 2),
                                   q * self.b / (v * k) * big_q.imag - np.diag(g_struct * w)]])
                    val, right = np.linalg.eig(a)
                    moving = np.flatnonzero(val.imag > 1.0)
                    pick = moving[np.argmin(np.abs(val[moving] - p))]
                    new = val[pick]
                    done = abs(new - p) < 1e-9 * abs(new)
                    p = new if step < 30 or done else 0.5 * (p + new)
                    if done:
                        break
                if abs(p.imag - old.imag) > 2 * np.pi * 40:   # it jumped to another branch
                    p = complex(np.nan, np.nan)
                row.append(p)
                shapes.append(right[:n, pick])
            guess = np.array(row)
            out.append(row)
            vec.append(shapes)
        return (np.array(out), np.array(vec)) if vectors else np.array(out)

    def divergence(self, mach):
        """Dynamic pressures [Pa] at which the air alone can hold the wing bent, lowest first.

        They are the real, positive q in K u = q Q(0) u. An empty list means there is no divergence speed.
        Anything above 1 MPa, far beyond the speed of sound, is left out.
        """
        turn = self.modal_forces(mach)(K_LIST[0]).real / (2 * np.pi * self.freq[:, None]) ** 2
        q = 1 / np.linalg.eigvals(turn).astype(complex)
        return sorted(float(x.real) for x in q if abs(x.imag) < 1e-6 * abs(x) and 0 < x.real < 1e6)

    def held_at(self, alpha, speed, mach):
        """Modal amplitudes when the wing sits in the stream at a small fixed incidence alpha [rad], nose up."""
        p, q = self.panel, 0.5 * self.rho * speed ** 2
        lift = dlm.pressures(p, K_LIST[0], mach, np.zeros((p.y.size, 1)), np.full((p.y.size, 1), -alpha)).real
        stiff = np.diag((2 * np.pi * self.freq) ** 2) - q * self.modal_forces(mach)(K_LIST[0]).real
        return np.linalg.solve(stiff, q * p.area * self.h_load.T @ lift[:, 0])

    def shaken(self, freqs, speed, mach, modal_force):
        """Modal amplitudes when a force modal_force * exp(i omega t) acts, one row per frequency."""
        w = 2 * np.pi * self.freq
        q = 0.5 * self.rho * speed ** 2
        k_of_f = 2 * np.pi * np.asarray(freqs) * self.b / speed if speed else np.zeros(len(freqs))
        grid = np.unique(np.r_[K_LIST, np.linspace(0.001, max(k_of_f.max(), 0.01), 40)])
        forces = self.modal_forces(mach, grid) if speed else None
        out = []
        for f, k in zip(freqs, k_of_f):
            aero = q * forces(k) if speed else 0.0
            out.append(np.linalg.solve(np.diag(w ** 2 - (2 * np.pi * f) ** 2) - aero, modal_force))
        return np.array(out)


def crossings(speeds, p, noise=1e-6):
    """Speeds where a root's damping changes sign: [(root, kind, V, f)], by linear interpolation."""
    speeds, out = np.asarray(speeds), []
    for r in range(p.shape[1]):
        for i in range(len(speeds) - 1):
            a, b = p[i, r], p[i + 1, r]
            if min(a.imag, b.imag) < 1 or max(abs(a.real), abs(b.real)) < noise * a.imag:
                continue
            ga, gb = 2 * a.real / a.imag, 2 * b.real / b.imag
            if ga * gb < 0:
                s = -ga / (gb - ga)
                out.append((r + 1, "flutter" if ga < 0 else "stable again",
                            float(speeds[i] + s * (speeds[i + 1] - speeds[i])),
                            float((a.imag + s * (b.imag - a.imag)) / (2 * np.pi))))
    return sorted(out, key=lambda c: c[2])
