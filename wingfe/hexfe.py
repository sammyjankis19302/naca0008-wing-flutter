"""An independent check on SOL 103 and SOL 101: read a Nastran deck and solve it without Nastran.

It parses GRID, CHEXA, MAT1 and SPC1 from the fixed-field deck itself, builds 20-node bricks with
3 x 3 x 3 Gauss points and a consistent mass matrix, and solves

    K u = F               static
    K u = omega^2 M u     natural modes

If this gives Nastran's answers, then the mesh, the node ordering, the units, the material and the
supports in the deck all mean what they should.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

# natural coordinates of the 20 nodes, in Nastran's CHEXA order: 8 corners, then 12 mid-edges
_NODES = np.array([(-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1), (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1),
                   (0, -1, -1), (1, 0, -1), (0, 1, -1), (-1, 0, -1), (-1, -1, 0), (1, -1, 0), (1, 1, 0), (-1, 1, 0),
                   (0, -1, 1), (1, 0, 1), (0, 1, 1), (-1, 0, 1)], float)


def number(field):
    """A Nastran real: '1.5', '2.+9' (= 2e9), '-1.2-3' (= -1.2e-3); blank is zero."""
    s = field.strip()
    if not s:
        return 0.0
    for i in range(1, len(s)):
        if s[i] in "+-" and s[i - 1] not in "eEdD":
            s = s[:i] + "e" + s[i:]
            break
    return float(s.replace("D", "e").replace("d", "e"))


def read_deck(path):
    """dict(ids, xyz, elements, E, nu, rho, fixed) from the bulk data of a fixed-field deck.

    Cards with a star (MAT1*), as Patran writes them, have fields twice as wide.
    """
    with open(path) as fh:
        lines = fh.read().splitlines()
    grids, bricks, fixed, mat, i = {}, [], [], None, 0

    def fields(line):
        return [line[k:k + 8] for k in range(8, 72, 8)]

    while i < len(lines):
        name = lines[i][:8].strip()
        f = fields(lines[i])
        if name == "GRID":
            grids[int(f[0])] = [number(f[2]), number(f[3]), number(f[4])]
        elif name == "MAT1":
            mat = number(f[1]), number(f[3]), number(f[4])
        elif name == "MAT1*":
            mat = number(lines[i][24:40]), number(lines[i][56:72]), number(lines[i + 1][8:24])
        elif name in ("CHEXA", "SPC1"):
            card = f
            while i + 1 < len(lines) and lines[i + 1][:8].strip() == "" and lines[i + 1].strip():
                i += 1
                card += fields(lines[i])
            values = [int(x) for x in card[2:] if x.strip()]
            (bricks.append if name == "CHEXA" else fixed.extend)(values)
        i += 1
    ids = np.array(sorted(grids))
    where = np.full(ids.max() + 1, -1)
    where[ids] = np.arange(ids.size)
    return {"ids": ids, "xyz": np.array([grids[n] for n in ids]), "elements": where[np.array(bricks)],
            "E": mat[0], "nu": mat[1], "rho": mat[2], "fixed": where[np.array(sorted(set(fixed)))]}


def shape(point):
    """Values (20) and natural derivatives (20, 3) of the serendipity shape functions at one point."""
    n0, x = _NODES, np.asarray(point, float)
    one = 1 + x * n0
    corner = np.all(n0 != 0, axis=1)
    val, der = np.zeros(20), np.zeros((20, 3))
    s = (x * n0).sum(1) - 2
    prod = one.prod(1)
    val[corner] = 0.125 * (prod * s)[corner]
    for d in range(3):
        a, b = [i for i in range(3) if i != d]
        der[corner, d] = 0.125 * (n0[:, d] * one[:, a] * one[:, b] * (s + one[:, d]))[corner]
        edge = n0[:, d] == 0                              # the 4 mid-edge nodes along direction d
        val[edge] = 0.25 * ((1 - x[d] ** 2) * one[:, a] * one[:, b])[edge]
        der[edge, d] = 0.25 * (-2 * x[d] * one[:, a] * one[:, b])[edge]
        der[edge, a] = 0.25 * ((1 - x[d] ** 2) * n0[:, a] * one[:, b])[edge]
        der[edge, b] = 0.25 * ((1 - x[d] ** 2) * one[:, a] * n0[:, b])[edge]
    return val, der


def gauss():
    g, w = np.array([-np.sqrt(0.6), 0.0, np.sqrt(0.6)]), np.array([5, 8, 5]) / 9
    return [((g[i], g[j], g[k]), w[i] * w[j] * w[k]) for i in range(3) for j in range(3) for k in range(3)]


def material(E, nu, poisson=None):
    """The 6 x 6 elastic matrix, in the order xx, yy, zz, xy, yz, xz.

    poisson, if given, replaces Poisson's ratio only where stretching one way shrinks the other two. E and the
    shear stiffness stay as they are. No longer nylon, but it shows what that one effect does.
    """
    c = nu if poisson is None else poisson
    soft = np.diag([(1 + c) / E] * 3 + [2 * (1 + nu) / E] * 3)
    soft[:3, :3] -= c / E
    return np.linalg.inv(soft)


def assemble(deck, poisson=None):
    """Stiffness K, mass M (sparse, 3 dof per node), the free dof, and the total mass."""
    dm = material(deck["E"], deck["nu"], poisson)
    con, xe = deck["elements"], deck["xyz"][deck["elements"]]
    ne = len(con)
    ke, me, mass = np.zeros((ne, 60, 60)), np.zeros((ne, 20, 20)), 0.0
    for point, weight in gauss():
        val, der = shape(point)
        jac = np.einsum("ni,enj->eij", der, xe)
        det = np.linalg.det(jac)
        if det.min() <= 0:
            raise ValueError("a brick is inside out: check the CHEXA node order")
        dx = np.einsum("eij,nj->eni", np.linalg.inv(jac), der)
        b = np.zeros((ne, 6, 60))
        for r, (dof, d) in enumerate([(0, 0), (1, 1), (2, 2)]):
            b[:, r, dof::3] = dx[:, :, d]
        for r, (p, q) in zip((3, 4, 5), ((0, 1), (1, 2), (0, 2))):
            b[:, r, p::3], b[:, r, q::3] = dx[:, :, q], dx[:, :, p]
        ke += np.einsum("eri,rs,esj,e->eij", b, dm, b, det * weight, optimize=True)
        me += deck["rho"] * np.einsum("i,j,e->eij", val, val, det * weight)
        mass += deck["rho"] * det.sum() * weight
    n = 3 * len(deck["xyz"])
    dof = (3 * con[:, :, None] + np.arange(3)).reshape(ne, 60)
    rows, cols = np.repeat(dof, 60, 1).ravel(), np.tile(dof, (1, 60)).ravel()
    stiff = sp.csc_matrix((ke.ravel(), (rows, cols)), (n, n))
    mm = np.zeros((ne, 60, 60))
    for d in range(3):
        mm[:, d::3, d::3] = me
    massm = sp.csc_matrix((mm.ravel(), (rows, cols)), (n, n))
    held = (3 * deck["fixed"][:, None] + np.arange(3)).ravel()
    return stiff, massm, np.setdiff1d(np.arange(n), held), mass


def modes(deck, count=7, poisson=None):
    """(frequencies in Hz, shapes [mode, node, 3] with unit modal mass, total mass in kg)."""
    stiff, massm, free, mass = assemble(deck, poisson)
    val, vec = spla.eigsh(stiff[free][:, free], k=count, M=massm[free][:, free], sigma=0.0, which="LM")
    order = np.argsort(val)
    full = np.zeros((count, stiff.shape[0]))
    full[:, free] = vec[:, order].T
    return np.sqrt(val[order]) / (2 * np.pi), full.reshape(count, -1, 3), mass


def static(deck, force):
    """Displacement (nodes, 3) under a nodal force array of the same shape."""
    stiff, _, free, _ = assemble(deck)
    u = np.zeros(stiff.shape[0])
    u[free] = spla.spsolve(stiff[free][:, free], np.asarray(force, float).ravel()[free])
    return u.reshape(-1, 3)


def flexibility(deck, nodes, poisson=None):
    """How far every node in the list rises (Z) when each of them in turn is pushed up with 1 N."""
    stiff, _, free, _ = assemble(deck, poisson)
    row = np.full(stiff.shape[0], -1)
    row[free] = np.arange(free.size)
    row = row[3 * np.asarray(nodes) + 2]
    push = np.zeros((free.size, len(nodes)))
    push[row, np.arange(len(nodes))] = 1.0
    return spla.splu(stiff[free][:, free]).solve(push)[row]
