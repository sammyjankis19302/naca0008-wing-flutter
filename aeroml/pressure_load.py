"""From the network's pressure to a Nastran load case: PLOAD4 cards for SOL 101.

    python -m aeroml.pressure_load 0008 --alpha 2 --speed 40 > pressure.bdf

The network gives Cp around the section. Every brick face on the wing's skin gets the gauge pressure
p = Cp q of its own chord position. The same section pressure is used at every span station (strip
theory), so the load does not fall off towards the tip as it would on a real wing.

On a solid element PLOAD4 presses *into* the brick when p is positive. G1 and G34 are two opposite
corners of the loaded face.
"""
import argparse

import numpy as np

from wingfe import hexfe
from wingfe.mesh import build, field

from .networks import SteadyModel
from .sections import parse

SOUND, RHO = 340.3, 1.225
_UPPER, _LOWER = (0, 1, 5, 4), (3, 2, 6, 7)               # corners of the outer face in CHEXA order


def skin(mesh, nx=24, ny=4, nz=24):
    """[(brick id, 'upper' or 'lower', the 4 corner ids, chord position of the face centre)]"""
    out = []
    for k in range(nz):
        for i in range(nx):
            for j, side, corners in ((0, "upper", _UPPER), (ny - 1, "lower", _LOWER)):
                brick = 1 + i + nx * (j + ny * k)
                ids = [mesh["bricks"][brick - 1][c] for c in corners]
                out.append((brick, side, ids, float(np.mean([mesh["nodes"][n][0] for n in ids]))))
    return out


def pressures(faces, code="0008", alpha=2.0, speed=40.0, chord=0.05, kind="field"):
    """Gauge pressure [Pa] on every face, from the steady network."""
    net = SteadyModel(kind)
    upper, lower = net.predict(*parse(code), alpha, speed / SOUND)
    q = 0.5 * RHO * speed ** 2
    return np.array([q * np.interp(x / chord, net.x, upper if side == "upper" else lower) for _, side, _, x in faces])


def cards(faces, p, load_id=10):
    return "\n".join("PLOAD4  " + field(load_id) + field(brick) + field(float(v)) + " " * 24 + field(ids[0]) + field(ids[2])
                     for (brick, _, ids, _), v in zip(faces, p))


def nodal_forces(mesh, faces, p):
    """The same load as consistent nodal forces, for the independent check in wingfe/hexfe.py."""
    order = sorted(mesh["nodes"])
    where = {n: i for i, n in enumerate(order)}
    xyz = np.array([mesh["nodes"][n] for n in order])
    force = np.zeros_like(xyz)
    gauss = [(-np.sqrt(0.6), 5 / 9), (0.0, 8 / 9), (np.sqrt(0.6), 5 / 9)]
    for (brick, side, _, _), v in zip(faces, p):
        con = [where[n] for n in mesh["bricks"][brick - 1]]
        out = 1.0 if side == "upper" else -1.0            # the outward normal points up or down
        for a, wa in gauss:
            for c, wc in gauss:
                val, der = hexfe.shape((a, -out, c))
                along, span = der[:, 0] @ xyz[con], der[:, 2] @ xyz[con]
                normal = np.cross(along, span)
                normal *= out * np.sign(normal[2])
                force[con] -= v * wa * wc * np.outer(val, normal)
    return force


def main():
    ask = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ask.add_argument("naca", help="4-digit code; the mesh in this repository is a 0008")
    ask.add_argument("--alpha", type=float, default=2.0, help="incidence in degrees, -4 to 8")
    ask.add_argument("--speed", type=float, default=40.0, help="airspeed in m/s, up to 170")
    a = ask.parse_args()
    faces = skin(build())
    print(cards(faces, pressures(faces, a.naca, a.alpha, a.speed)))


if __name__ == "__main__":
    main()
