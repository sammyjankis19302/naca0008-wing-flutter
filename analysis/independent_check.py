"""The same questions answered without Nastran: the independent finite elements, spline, doublet lattice and p-k.

Only the wing itself is shared with Nastran: the mesh, the material, the clamp and the choice of spline
points are read from the decks. Takes about a minute, most of it in the finite-element solutions.

Writes results/check_modes.csv, results/check_flutter.csv, results/check_static.csv,
figures/independent-check.png, figures/textbook-estimate.png
"""
import numpy as np

import f06
import flutter
import plotstyle as ps
import wingplot as wp
from aeroml import pressure_load
from flutterlab.pk import Wing, crossings
from flutterlab.strip import StripWing, straight_sections
from plotstyle import plt
from wingfe import hexfe, mesh

SOUND = 340.3


def matched(v):
    return v / SOUND


def wings(freq, shapes):
    """The panel used in the decks, and a finer one."""
    pts = wp.spline_points()
    xy, w = wp.medium()["xyz"][pts, :2], shapes[:, pts, 2].T
    return Wing(freq, xy, w), Wing(freq, xy, w, nspan=20, nchord=12)


def structure():
    """Natural modes from the independent finite elements, on the coarse and the medium mesh."""
    rows, medium = [], None
    for name in ("coarse", "medium"):
        deck = hexfe.read_deck(ps.ROOT / f"nastran/mesh/wing_{name}.bdf")
        freq, shapes, mass = hexfe.modes(deck, 7)
        rows += [(name, i + 1, float(f)) for i, f in enumerate(freq)]
        medium = freq, shapes
        print(f"{name} mesh: {mass * 1e3:.2f} g, modes " + ", ".join(f"{f:.2f}" for f in freq) + " Hz")
    ps.write_csv("check_modes.csv", ["mesh", "mode", "f_Hz"], rows, 6)
    return medium


def static_case():
    """The pressure load of SOL 101, solved here."""
    m = mesh.build()
    faces = pressure_load.skin(m)
    u = hexfe.static(wp.medium(), pressure_load.nodal_forces(m, faces, pressure_load.pressures(faces)))
    disp, _ = f06.static("wing_pload_v40_a2.f06.xz")
    ref = np.array([disp[g] for g in wp.medium()["ids"]])
    tip = np.isclose(wp.medium()["xyz"][:, 1], 0.20)
    lead, trail = wp.row(11330), wp.row(11424)

    def twist(d):
        return float(np.degrees((d[lead, 2] - d[trail, 2]) / 0.05))
    rows = [("tip deflection, mm", 1e3 * float(ref[tip, 2].mean()), 1e3 * float(u[tip, 2].mean())),
            ("tip twist, deg", twist(ref), twist(u))]
    ps.write_csv("check_static.csv", ["quantity", "Nastran_SOL_101", "independent"], rows)
    for r in rows:
        print(f"{r[0]}: Nastran {r[1]:.4f}, independent {r[2]:.4f}")


def flutter_speeds(modes):
    """Every way of finding the flutter speeds, side by side."""
    nastran = wp.shapes()
    v = np.arange(20, 160.1, 2.5)
    rows = [("Nastran SOL 145", c["kind"], c["V"], c["f"]) for c in flutter.points()]
    coarse, fine = wings(*modes)
    cases = [("independent solver, its own modes", coarse), ("independent solver, its own modes, 20 x 12 boxes", fine),
             ("independent aerodynamics, Nastran's modes", wings(nastran["freq"], nastran["modes"])[0])]
    pts = wp.spline_points()
    xy = wp.medium()["xyz"][pts, :2]
    rigid = straight_sections(xy, nastran["modes"][:, pts, 2].T, 0.025)[3]
    cases.append(("independent aerodynamics, Nastran's modes, sections kept straight", Wing(nastran["freq"], xy, rigid)))
    pair = Wing(nastran["freq"][1:3], xy, nastran["modes"][1:3, pts, 2].T)
    cases.append(("independent aerodynamics, Nastran's second bending and torsion only", pair))
    for label, use in (("strip theory, first bending and torsion only", [0, 2]), ("strip theory, 7 modes", range(7))):
        use = list(use)
        cases.append((label, StripWing(nastran["freq"][use], xy, nastran["modes"][use][:, pts, 2].T)))
    curves = {}
    for label, wing in cases:
        p = wing.roots(v, matched if "strip" not in label else 0.0)
        curves[label] = p
        seen = set()
        for _, kind, speed, f in crossings(v, p):
            if round(speed, 1) not in seen:
                rows.append((label, kind, speed, f))
                seen.add(round(speed, 1))
    ps.write_csv("check_flutter.csv", ["method", "event", "V_mps", "f_Hz"], rows)
    for r in rows:
        print(f"  {r[0]:66s} {r[1]:13s} {r[2]:7.2f} m/s {r[3]:7.2f} Hz")
    return v, curves


def draw(v, curves):
    p = curves["independent solver, its own modes"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 4.5), constrained_layout=True)
    for i, (name, runs) in enumerate(flutter.curves().items()):
        col = ps.MODE[name]
        for m, vs, g, f, _ in runs[:3]:
            lo, hi = {0.15: (0, 86), 0.30: (86, 121), 0.40: (121, 161)}[m]
            keep = (vs > lo) & (vs < hi) & (f > 0)
            a.plot(vs[keep], g[keep], "o", ms=5, mfc=ps.SURFACE, mec=col, mew=1.4)
            b.plot(vs[keep], f[keep], "o", ms=5, mfc=ps.SURFACE, mec=col, mew=1.4)
        a.plot(v, 2 * p[:, i].real / p[:, i].imag, color=col, lw=1.7)
        b.plot(v, p[:, i].imag / (2 * np.pi), color=col, lw=1.7, label=name)
    a.axhline(0, color=ps.INK, lw=1)
    a.set(xlim=(15, 160), ylim=(-0.45, 0.42), xlabel="airspeed [m/s]", ylabel="damping g")
    b.set(xlim=(15, 160), ylim=(0, 190), xlabel="airspeed [m/s]", ylabel="frequency [Hz]")
    a.set_title("Damping")
    b.set_title("Frequency")
    b.text(24, 175, "torsion", color=ps.INK2)
    b.text(24, 100, "second bending", color=ps.INK2)
    b.text(24, 25, "first bending", color=ps.INK2)
    line, = a.plot([], [], color=ps.MUTED, lw=1.7, label="independent solver, no Nastran")
    dot, = a.plot([], [], "o", ms=5, mfc=ps.SURFACE, mec=ps.MUTED, mew=1.4, label="Nastran SOL 145")
    a.legend(handles=[dot, line], loc="upper left")
    ps.save(fig, "independent-check.png")


def draw_textbook(v, curves):
    """What strip theory sees, with two modes and with seven, next to Nastran."""
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.2), sharey=True, constrained_layout=True)
    cases = [("strip theory, first bending and torsion only", {1: "torsion"}, "Two modes: the textbook estimate"),
             ("strip theory, 7 modes", {1: "second bending", 2: "torsion"}, "All seven modes, still strip theory")]
    first, _, second = flutter.points()
    for ax, (label, roots, title) in zip(axes, cases):
        for name in ("second bending", "torsion"):
            for m, vs, g, f, _ in flutter.curves()[name][:3]:
                lo, hi = {0.15: (0, 86), 0.30: (86, 121), 0.40: (121, 161)}[m]
                keep = (vs > lo) & (vs < hi)
                ax.plot(vs[keep], g[keep], "o", ms=4.5, mfc=ps.SURFACE, mec=ps.MODE[name], mew=1.3)
        p = curves[label]
        for i, name in roots.items():
            ax.plot(v, 2 * p[:, i].real / p[:, i].imag, color=ps.MODE[name], lw=1.9, ls=(0, (5, 2)))
        kind, speed, freq = next((k, s, f) for _, k, s, f in crossings(v, p) if k == "flutter")
        ax.axhline(0, color=ps.INK, lw=1)
        ax.axvline(first["V"], color=ps.MUTED, lw=1, ls=(0, (2, 2)))
        ax.text(first["V"] - 1.5, 0.27, f"Nastran: flutter\nstarts at {first['V']:.0f} m/s", ha="right", fontsize=9, color=ps.INK2)
        ax.plot(speed, 0, "D", ms=8, mfc=ps.SURFACE, mec=ps.INK, mew=1.6, zorder=6)
        ax.annotate(f"strip theory says\n{speed:.0f} m/s, {freq:.0f} Hz", (speed, 0), (139, -0.36), fontsize=9.5, fontweight="bold",
                    arrowprops=dict(arrowstyle="-", color=ps.MUTED, lw=0.8, shrinkB=5))
        ax.set(xlim=(40, 170), ylim=(-0.45, 0.36), xlabel="airspeed [m/s]")
        ax.set_title(title)
    axes[0].set_ylabel("damping g")
    axes[0].legend(handles=[plt.Line2D([], [], ls="", marker="o", ms=5, mfc=ps.SURFACE, mec=ps.MUTED, mew=1.3, label="Nastran SOL 145"),
                            plt.Line2D([], [], color=ps.MUTED, lw=1.9, ls=(0, (5, 2)), label="strip theory")], loc="lower left", fontsize=9)
    axes[1].legend(handles=[plt.Line2D([], [], color=ps.MODE[n], lw=4, label=n) for n in ("second bending", "torsion")],
                   loc="lower left", fontsize=9, handlelength=1.0)
    ps.save(fig, "textbook-estimate.png")


def main():
    modes = structure()
    static_case()
    v, curves = flutter_speeds(modes)
    draw(v, curves)
    draw_textbook(v, curves)


if __name__ == "__main__":
    main()
