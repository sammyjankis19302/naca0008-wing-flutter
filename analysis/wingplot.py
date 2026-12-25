"""Draw the finite-element wing in 3-D: its real brick faces, projected, shaded and sorted by depth."""
from functools import lru_cache

import numpy as np
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import to_rgb

import plotstyle as ps
from wingfe import hexfe

_FACES = [(0, 1, 5, 4), (3, 2, 6, 7), (0, 1, 2, 3), (4, 5, 6, 7), (0, 3, 7, 4), (1, 2, 6, 5)]


@lru_cache(maxsize=None)
def medium():
    """The medium mesh, with its outside faces: dict(ids, xyz, elements, ..., faces, midplane)."""
    deck = hexfe.read_deck(ps.ROOT / "nastran" / "mesh" / "wing_medium.bdf")
    quads = np.concatenate([deck["elements"][:, f] for f in _FACES])
    _, first, count = np.unique(np.sort(quads, axis=1), axis=0, return_index=True, return_counts=True)
    deck["faces"] = quads[first[count == 1]]              # a face that belongs to one brick is outside
    return deck


@lru_cache(maxsize=None)
def spline_points():
    """Row numbers, in the medium mesh, of the 625 grids that drive the aerodynamic panel."""
    text = [s for s in (ps.ROOT / "nastran/mesh/spline_points.bdf").read_text().splitlines() if not s.startswith("$")]
    ids = [int(s[k:k + 8]) for s in text for k in range(8, 72, 8) if s[k:k + 8].strip()][1:]
    return np.searchsorted(medium()["ids"], ids)


def row(grid):
    """Row number of a grid id."""
    return int(np.searchsorted(medium()["ids"], grid))


class View:
    """Orthographic camera. azim, elev in degrees; world axes are the deck's (x chord, y span, z up)."""

    def __init__(self, azim=-62, elev=26):
        a, e = np.radians([azim, elev])
        self.toward = np.array([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)])
        self.right = np.array([-np.sin(a), np.cos(a), 0.0])
        self.up = np.cross(self.toward, self.right)

    def flat(self, xyz):
        xyz = np.asarray(xyz, float)
        return np.stack([xyz @ self.right, xyz @ self.up], -1)

    def draw(self, ax, xyz, colour, faces=None, edge="#ffffff", edge_width=0.25, shade=0.38, zorder=3):
        """colour: one value (hex string) or an (n_faces, 3) array."""
        faces = medium()["faces"] if faces is None else faces
        quad = xyz[faces]
        normal = np.cross(quad[:, 2] - quad[:, 0], quad[:, 3] - quad[:, 1])
        normal /= np.linalg.norm(normal, axis=1, keepdims=True) + 1e-30
        light = np.array([0.25, -0.35, 0.90])
        bright = 1 - shade * (1 - np.abs(normal @ (light / np.linalg.norm(light))))
        rgb = np.tile(to_rgb(colour), (len(faces), 1)) if isinstance(colour, str) else np.asarray(colour)[:, :3]
        order = np.argsort((quad @ self.toward).mean(1))  # far faces first
        ax.add_collection(PolyCollection(self.flat(quad)[order], facecolors=np.clip(rgb * bright[:, None], 0, 1)[order],
                                         edgecolors=edge, linewidths=edge_width, zorder=zorder))

    def line(self, ax, xyz, **style):
        p = self.flat(xyz)
        return ax.plot(p[:, 0], p[:, 1], **style)

    def wall(self, ax, y=0.0, size=(-0.028, 0.078, -0.030, 0.030), zorder=1):
        """The clamp: a hatched plate in the plane y = 0."""
        x0, x1, z0, z1 = size
        p = np.array([(x0, y, z0), (x1, y, z0), (x1, y, z1), (x0, y, z1)])
        ax.add_collection(PolyCollection([self.flat(p)], facecolors="#ecebe4", edgecolors=ps.AXIS, linewidths=0.8, zorder=zorder))
        lines, wide, high = [], x1 - x0, z1 - z0
        for s in np.arange(-high, wide, 0.0065):
            a, b = max(s, 0), min(s + high, wide)
            lines.append(self.flat(np.array([(x0 + a, y, z0 + a - s), (x0 + b, y, z0 + b - s)])))
        ax.add_collection(LineCollection(lines, colors=ps.AXIS, linewidths=0.5, zorder=zorder))

    def flow(self, ax, start, length=0.03, text="air", **kw):
        a, b = self.flat(np.array([start, np.add(start, (length, 0, 0))]))
        ax.annotate("", b, a, arrowprops=dict(arrowstyle="-|>", color=ps.INK2, lw=1.4), zorder=8)
        if text:
            ax.text(*(a - (b - a) * 0.12), text, color=ps.INK2, fontsize=8.5, ha="right", va="center", zorder=8, **kw)


def bare(ax):
    """No axes, equal scales."""
    ax.set_aspect("equal")
    ax.axis("off")
    ax.autoscale_view()


def shapes():
    """data/shapes_medium.npz with a fixed sign: every mode has the tip up, and torsion the nose up."""
    with np.load(ps.ROOT / "data" / "shapes_medium.npz") as f:
        s = {k: f[k] for k in f.files}
    lead, mid, trail = (row(g) for g in (11330, 11376, 11424))
    for m, shape in enumerate(s["modes"]):
        sign = shape[lead, 2] - shape[trail, 2] if m == 2 else shape[mid, 2]
        if abs(sign) > 1e-3 and sign < 0:
            s["modes"][m] *= -1
    return s
