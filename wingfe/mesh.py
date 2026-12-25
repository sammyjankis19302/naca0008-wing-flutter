"""Write the wing as Nastran GRID and CHEXA cards.

The wing is a block of bricks, bent into shape: nx along the chord, ny through the thickness, nz along
the span. Every brick has 20 nodes (corners and mid-edges), so it can bend without locking.

    X chord (the flow direction)     Y span (clamped at Y = 0)     Z thickness (mid-plane at Z = 0)

    python -m wingfe.mesh 24 4 24 my_wing.bdf      write a mesh of your own

The three meshes in nastran/mesh/ came out of this file; tests/test_decks.py checks that they still do.
"""
import sys

import numpy as np

from .naca import half_thickness

# CHEXA node order: 8 corners as (chord, thickness, span) steps, then the 12 mid-edges between them
_CORNERS = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
_EDGES = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 5), (2, 6), (3, 7), (4, 5), (5, 6), (6, 7), (7, 4)]


def real(x):
    """A number in at most 8 characters, the way Nastran likes it: always a decimal point, no 'E'.

    Of all the ways to write x in 8 characters, the most accurate one wins; ties go to plain decimals.
    """
    if x == 0:
        return "0."
    options = []
    for k in range(1, 8):
        s = f"{x:.{k}f}"
        options.append(s.replace("0.", ".", 1) if s.lstrip("-").startswith("0.") else s)
    for k in range(6):
        m, e = f"{x:.{k}E}".split("E")
        options.append(f"{m if '.' in m else m + '.'}{int(e):+d}")
    best = None
    for s in options:
        if len(s) > 8:
            continue
        cut = max(s.rfind("+"), s.rfind("-"))
        value = float(s[:cut] + "e" + s[cut:]) if cut > 0 else float(s)
        score = (round(abs(value - x) / abs(x), 9), cut > 0, len(s), s)
        best = score if best is None or score < best else best
    return best[-1]


def field(v):
    """One 8-character field."""
    text = v if isinstance(v, str) else str(int(v)) if isinstance(v, (int, np.integer)) else real(float(v))
    return text.ljust(8)


def card(name, values):
    """A fixed-field card, eight values to a line."""
    lines = []
    for i in range(0, len(values), 8):
        lines.append(((name if i == 0 else "").ljust(8) + "".join(field(v) for v in values[i:i + 8])).rstrip())
    return "\n".join(lines)


def point(xi, eta, zeta, chord=0.05, span=0.20, t=0.08, blunt=2e-3):
    """Position in the wing of a point in the unit block.

    xi runs along the chord, crowded towards both edges; eta from the upper to the lower skin; zeta
    along the span. At the two edges the thickness is not allowed below 2 * blunt * chord (0.2 mm):
    a perfectly sharp edge would squash the bricks flat.
    """
    x = 0.5 * (1 - np.cos(np.pi * (0.002 + 0.998 * xi)))
    y = max(half_thickness(x, t), blunt)
    return np.array([x * chord, zeta * span, -(2 * eta - 1) * y * chord])


def build(nx=24, ny=4, nz=24, **shape):
    """dict(nodes {id: xyz}, bricks [[20 ids]], root [ids at Y = 0], spline [mid-plane corner ids])."""
    ids, bricks = {}, []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                corner = [(2 * (i + a), 2 * (j + b), 2 * (k + c)) for a, b, c in _CORNERS]
                middle = [tuple((p + q) // 2 for p, q in zip(corner[m], corner[n])) for m, n in _EDGES]
                bricks.append([ids.setdefault(n, len(ids) + 1) for n in corner + middle])

    def corner_xyz(n):
        return point(n[0] / (2 * nx), n[1] / (2 * ny), n[2] / (2 * nz), **shape)

    nodes = {}
    for n, number in ids.items():
        odd = [a for a in range(3) if n[a] % 2]
        if odd:                                           # mid-edge nodes sit half-way: straight edges
            step = np.eye(3, dtype=int)[odd[0]]
            nodes[number] = 0.5 * (corner_xyz(tuple(np.array(n) - step)) + corner_xyz(tuple(np.array(n) + step)))
        else:
            nodes[number] = corner_xyz(n)
    return {"nodes": nodes, "bricks": bricks,
            "root": sorted(v for n, v in ids.items() if n[2] == 0),
            "spline": sorted(v for n, v in ids.items() if n[1] == ny and n[0] % 2 == 0 and n[2] % 2 == 0)}


def cards(mesh, E=2.0e9, nu=0.35, rho=1140.0):
    """GRID, CHEXA, PSOLID, MAT1 and the clamped root as text."""
    out = ["GRID    " + field(n) + " " * 8 + "".join(field(v) for v in mesh["nodes"][n]) for n in sorted(mesh["nodes"])]
    out += [card("CHEXA", [e, 1] + ids) for e, ids in enumerate(mesh["bricks"], start=1)]
    out += [card("PSOLID", [1, 1]), "MAT1    " + field(1) + field(E) + " " * 8 + field(nu) + field(rho),
            card("SPC1", [1, "123456"] + mesh["root"])]
    return "\n".join(out)


if __name__ == "__main__":
    nx, ny, nz = (int(a) for a in sys.argv[1:4])
    with open(sys.argv[4], "w") as fh:
        fh.write(cards(build(nx, ny, nz)) + "\n")
