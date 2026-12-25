"""NACA 4-digit sections: '2412' means 2 % camber, at 40 % of the chord, 12 % thick."""
import numpy as np

from wingfe.naca import half_thickness


def parse(code):
    """'0008' -> (m, p, t) = (0, 0.4, 0.08). Without camber its position p means nothing; it is set to 0.4."""
    code = str(code).strip().zfill(4)
    m, p, t = int(code[0]) / 100, int(code[1]) / 10, int(code[2:]) / 100
    return m, (p if m > 0 else 0.4), t


def camber(x, m, p):
    """Height and slope of the mean line."""
    x = np.asarray(x, float)
    if m <= 0:
        return np.zeros_like(x), np.zeros_like(x)
    front = x < p
    y = np.where(front, m / p ** 2 * (2 * p * x - x ** 2), m / (1 - p) ** 2 * (1 - 2 * p + 2 * p * x - x ** 2))
    slope = np.where(front, 2 * m / p ** 2 * (p - x), 2 * m / (1 - p) ** 2 * (p - x))
    return y, slope


def outline(m, p, t, n_half=80):
    """Closed polygon of unit chord: trailing edge, lower side, leading edge, upper side, trailing edge.
    Points are crowded towards both edges, where the pressure changes fastest."""
    x = 0.5 * (1 - np.cos(np.linspace(0, np.pi, n_half + 1)))
    yt = half_thickness(x, t)
    yc, slope = camber(x, m, p)
    a = np.arctan(slope)
    upper = x - yt * np.sin(a), yc + yt * np.cos(a)
    lower = x + yt * np.sin(a), yc - yt * np.cos(a)
    return np.concatenate([lower[0][::-1], upper[0][1:]]), np.concatenate([lower[1][::-1], upper[1][1:]])


def stations(n=60):
    """The chord positions at which the networks give the pressure (the same on both sides)."""
    return 0.5 * (1 - np.cos(np.linspace(0, np.pi, n + 2)[1:-1]))
