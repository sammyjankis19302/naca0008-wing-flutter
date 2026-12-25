"""Steady pressure on a section: the panel method of Hess and Smith.

The outline is cut into straight panels. Each panel carries a source of its own strength, and all of
them share one vortex strength. The strengths follow from two conditions: no flow through any panel,
and equal speed on the two sides of the trailing edge (the Kutta condition). Compressibility is added
with the Prandtl-Glauert rule, Cp / sqrt(1 - M^2). No viscosity, so no drag and no stall.
"""
import numpy as np

from .sections import outline, stations


def solve(m, p, t, alpha_deg, mach=0.0, n_half=80):
    """Cp on every panel, with Cl and Cm about the quarter chord (nose-up positive)."""
    x, y = outline(m, p, t, n_half)
    dx, dy = np.diff(x), np.diff(y)
    size = np.hypot(dx, dy)
    tx, ty = dx / size, dy / size
    nx, ny = -ty, tx                                      # outward normal
    xm, ym = 0.5 * (x[:-1] + x[1:]), 0.5 * (y[:-1] + y[1:])
    n = size.size

    # velocity at mid-point i from panel j, first in the axes of panel j
    rx, ry = xm[:, None] - x[None, :-1], ym[:, None] - y[None, :-1]
    along, off = rx * tx + ry * ty, rx * nx + ry * ny
    near, far = along ** 2 + off ** 2, (along - size) ** 2 + off ** 2
    angle = np.arctan2(off, along - size) - np.arctan2(off, along)
    np.fill_diagonal(angle, np.pi)
    np.fill_diagonal(near, 1.0)
    np.fill_diagonal(far, 1.0)
    log, turn = np.log(near / far) / (4 * np.pi), angle / (2 * np.pi)
    src_u, src_v = log * tx + turn * nx, log * ty + turn * ny
    vor_u, vor_v = (turn * tx - log * nx).sum(1), (turn * ty - log * ny).sum(1)

    a = np.radians(alpha_deg)
    ux, uy = np.cos(a), np.sin(a)
    big, rhs = np.zeros((n + 1, n + 1)), np.zeros(n + 1)
    big[:n, :n] = src_u * nx[:, None] + src_v * ny[:, None]
    big[:n, n] = vor_u * nx + vor_v * ny
    rhs[:n] = -(ux * nx + uy * ny)
    for k in (0, n - 1):                                  # Kutta: first and last panel
        big[n, :n] += src_u[k] * tx[k] + src_v[k] * ty[k]
        big[n, n] += vor_u[k] * tx[k] + vor_v[k] * ty[k]
        rhs[n] -= ux * tx[k] + uy * ty[k]
    s = np.linalg.solve(big, rhs)
    speed = (src_u @ s[:n] + vor_u * s[n] + ux) * tx + (src_v @ s[:n] + vor_v * s[n] + uy) * ty
    cp = (1 - speed ** 2) / np.sqrt(1 - mach ** 2)
    fx, fy = -np.sum(cp * nx * size), -np.sum(cp * ny * size)
    return {"x": xm, "cp": cp, "n_half": n_half, "cl": fy * np.cos(a) - fx * np.sin(a),
            "cm": np.sum(cp * size * (ny * (xm - 0.25) - nx * ym))}


def surface_cp(m, p, t, alpha_deg, mach=0.0, n_stations=60, n_half=80):
    """[Cp upper, Cp lower] at the fixed stations, and Cl, Cm: one training example."""
    r = solve(m, p, t, alpha_deg, mach, n_half)
    xs, h = stations(n_stations), r["n_half"]
    return (np.concatenate([np.interp(xs, r["x"][h:], r["cp"][h:]),
                            np.interp(xs, r["x"][:h][::-1], r["cp"][:h][::-1])]), r["cl"], r["cm"])


def normal_force(cp, x):
    """Section normal force from [Cp upper, Cp lower] at the stations x (last axis of cp)."""
    n = len(x)
    jump = cp[..., n:] - cp[..., :n]
    xe = np.concatenate([[0.0], x, [1.0]])
    je = np.concatenate([jump[..., :1], jump, jump[..., -1:]], axis=-1)
    return np.sum(0.5 * (je[..., 1:] + je[..., :-1]) * np.diff(xe), axis=-1)
