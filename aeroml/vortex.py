"""Pressure on a thin section that heaves or pitches: a vortex method that marches in time.

Katz and Plotkin, Low-Speed Aerodynamics, chapter 13. The chord is cut into short panels, each with a
vortex at its 1/4 point and a no-flow condition at its 3/4 point. Whenever the lift changes, a vortex
of opposite strength leaves the trailing edge and drifts away downstream. That wake is why the lift
lags behind the motion.

    motion      z(x, t) = h(t) - alpha(t) (x - x_axis)         h up, alpha nose-up
    k           omega c / (2 U)

Results are complex amplitudes for unit motion: alpha of 1 rad, or h of one chord.
"""
import numpy as np
from scipy.special import hankel2


def theodorsen(k):
    """Theodorsen's function C(k): what the wake leaves of the steady lift, and with how much lag."""
    h1, h0 = hankel2(1, k), hankel2(0, k)
    return h1 / (h1 + 1j * h0)


def theodorsen_cl(k, motion="pitch", x_axis=0.25):
    """The exact lift coefficient of a flat plate in harmonic motion, for comparison."""
    k = np.asarray(k, float)
    a, c = 2 * x_axis - 1, theodorsen(k)
    if motion == "pitch":
        return np.pi * (1j * k + a * k ** 2) + 2 * np.pi * c * (1 + 1j * k * (0.5 - a))
    return 2 * (np.pi * k ** 2 - 2 * np.pi * c * 1j * k)


def harmonic(k, motion="pitch", x_axis=0.25, n=40, periods=4):
    """March a harmonic motion in time and return its first harmonic: x, dcp (lower minus upper), cl, cm."""
    omega = 2 * k                                         # chord = speed = 1
    per_period = int(max(80, np.ceil(np.pi * n / max(k, 1e-3) / 2)))
    dt = 2 * np.pi / omega / per_period
    steps = periods * per_period
    dx = 1.0 / n
    edge = np.arange(n) * dx
    x_vortex, x_wash, shed = edge + 0.25 * dx, edge + 0.75 * dx, 1 + 0.3 * dt
    # unknowns: the n bound vortices and the one now leaving. Last row: total circulation is conserved.
    system = np.ones((n + 1, n + 1))
    system[:n, :n] = -1 / (2 * np.pi * (x_wash[:, None] - x_vortex))
    system[:n, n] = -1 / (2 * np.pi * (x_wash - shed))
    inverse = np.linalg.inv(system)                       # the same at every step
    amp = 1e-3
    wake = np.zeros(steps + 1)
    old = np.zeros(n)
    reach = int(60 / dt)                                  # wake further than 60 chords away is dropped
    history = np.zeros((steps, n))
    # influence of a wake vortex shed j steps ago on every wash point
    age = np.arange(1, min(steps, reach) + 1)
    push = 1 / (2 * np.pi * (x_wash[:, None] - (shed + age * dt)))
    for s in range(1, steps + 1):
        t = s * dt
        if motion == "pitch":
            al, rate = amp * np.cos(omega * t), -amp * omega * np.sin(omega * t)
            wash = -rate * (x_wash - x_axis) - al
        else:
            wash = np.full(n, -amp * omega * np.sin(omega * t))
        back = min(s - 1, push.shape[1])
        if back:
            wash = wash + push[:, :back] @ wake[s - 1:s - 1 - back:-1] if s - 1 - back > 0 else \
                wash + push[:, :back] @ wake[1:s][::-1]
        now = inverse @ np.append(wash, old.sum())
        g, wake[s] = now[:n], now[n]
        history[s - 1] = 2 * (g / dx + np.cumsum(g - old) / dt)       # unsteady Bernoulli
        old = g
    last = slice(steps - per_period, steps)
    phase = np.exp(-1j * omega * dt * np.arange(1, steps + 1)[last])
    dcp = 2 / per_period / amp * (history[last] * phase[:, None]).sum(0)
    x = edge + 0.5 * dx
    return {"x": x, "dcp": dcp, "cl": dcp.sum() * dx, "cm": -(dcp * (x - 0.25)).sum() * dx}
