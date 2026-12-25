"""The infinite-plate spline: how structural motion reaches the aerodynamic boxes, and loads come back.

Harder and Desmarais (1972), the method behind Nastran's SPLINE1. Imagine an endless thin plate pinned
to the structural points at the heights they move to. Its bent shape,

    w(x, y) = a0 + a1 x + a2 y + sum_i F_i r_i^2 ln r_i^2,

passes through every structural point and gives the height and the slope anywhere else.
"""
import numpy as np


def _phi(r2):
    return r2 * np.log(np.where(r2 > 0, r2, 1.0))


def plate_spline(points, values, targets):
    """Values and d/dx slopes at the targets.

    points (n, 2) and targets (m, 2) are x, y positions; values is (n, motions).
    """
    size = np.ptp(points, axis=0).max()                   # scaled so the matrix is well conditioned
    p, t = points / size, targets / size
    n = len(p)
    lin = np.c_[np.ones(n), p]
    r2 = ((p[:, None] - p[None]) ** 2).sum(-1)
    system = np.block([[_phi(r2), lin], [lin.T, np.zeros((3, 3))]])
    coef = np.linalg.solve(system, np.r_[values, np.zeros((3, values.shape[1]))])
    diff = t[:, None] - p[None]
    r2 = (diff ** 2).sum(-1)
    height = _phi(r2) @ coef[:n] + np.c_[np.ones(len(t)), t] @ coef[n:]
    slope = 2 * diff[..., 0] * (np.log(np.where(r2 > 0, r2, 1.0)) + 1)
    return height, (slope @ coef[:n] + coef[n + 1]) / size
