"""The model itself: the wing, its mesh, its section, and the aerodynamic panel splined to it.

Writes figures/wing-and-mesh.png, figures/aero-panel.png, results/wing.csv
"""
import numpy as np

import f06
import flutter
import plotstyle as ps
import wingplot as wp
from flutterlab.dlm import Panel
from flutterlab.pk import K_LIST
from plotstyle import plt
from wingfe.naca import half_thickness, section


def draw_wing():
    wing = wp.medium()
    xyz = wing["xyz"]
    fig = plt.figure(figsize=(12.5, 4.9), constrained_layout=True)
    grid = fig.add_gridspec(2, 2, width_ratios=[1.55, 1], height_ratios=[1, 1.1])
    ax = fig.add_subplot(grid[:, 0])
    view = wp.View(32, 24)
    view.wall(ax)
    view.draw(ax, xyz, "#a9cbf2", edge="#2a5f9e", edge_width=0.3)
    for y in (0.045, 0.095, 0.145):
        view.flow(ax, (-0.062, y, 0), 0.040, "air" if y == 0.095 else None)

    def size(a, b, off, text):
        a, b, off = np.array(a), np.array(b), np.array(off)
        p, q = view.flat([a + off, b + off])
        ax.annotate("", q, p, arrowprops=dict(arrowstyle="<->", color=ps.INK2, lw=1))
        for u, v in ((a, p), (b, q)):
            w = view.flat([u])[0]
            ax.plot([w[0], v[0]], [w[1], v[1]], color=ps.AXIS, lw=0.7)
        ax.text(*((p + q) / 2 + (0, -0.0045)), text, ha="center", va="top", fontsize=9.5, color=ps.INK)
    size((0.05, 0, 0), (0.05, 0.2, 0), (0.016, 0, -0.008), "span 200 mm")
    p = view.flat([(0.025, 0.2, 0)])[0]
    ax.text(p[0] + 0.010, p[1] - 0.004, "chord\n50 mm", fontsize=9.5, va="center")
    q = view.flat([(0.078, 0, -0.030)])[0]
    ax.text(q[0] + 0.002, q[1] - 0.004, "root, clamped", fontsize=9.5, color=ps.INK2, va="top")
    wp.bare(ax)
    ax.set_title("2,304 bricks, 11,625 nodes, solid nylon", pad=2)

    ax = fig.add_subplot(grid[0, 1])
    tip = np.isclose(xyz[:, 1], 0.2)
    corners = set(wing["elements"][:, :8].ravel())
    pts = np.array([i for i in np.flatnonzero(tip) if i in corners])
    x, z = 1e3 * xyz[pts, 0], 1e3 * xyz[pts, 2]
    cols = np.unique(np.round(x, 5))
    layers = np.array([np.sort(z[np.isclose(x, c, atol=1e-4)]) for c in cols])
    ax.fill_between(cols, layers[:, 0], layers[:, -1], color="#dbe9fa", lw=0)
    ax.plot(cols, layers, color="#2a5f9e", lw=0.7)
    ax.vlines(cols, layers[:, 0], layers[:, -1], color="#2a5f9e", lw=0.7)
    ax.annotate("", (14.9, 2.0), (14.9, -2.0), arrowprops=dict(arrowstyle="<->", color=ps.ORANGE, lw=1.4))
    ax.text(15.9, 0.75, "4.0 mm", color=ps.INK, fontsize=9.5, bbox=dict(fc="#dbe9fa", ec="none", pad=0.8))
    ax.set(aspect="equal", xlim=(-2, 52), ylim=(-5, 5), xlabel="mm")
    ax.set_yticks([])
    ax.grid(False)
    ax.spines["left"].set_visible(False)
    ax.set_title("NACA 0008 section, 24 x 4 bricks")

    ax = fig.add_subplot(grid[1, 1])
    fine = np.linspace(0.90, 1.0, 200)
    ax.plot(50 * fine, 50 * half_thickness(fine), color=ps.ORANGE, lw=1.4, ls=(0, (4, 2)), label="exact NACA 0008")
    ax.plot(50 * fine, -50 * half_thickness(fine), color=ps.ORANGE, lw=1.4, ls=(0, (4, 2)))
    near = cols > 44
    ax.fill_between(cols[near], layers[near, 0], layers[near, -1], color="#dbe9fa", lw=0)
    ax.plot(cols[near], layers[near], color="#2a5f9e", lw=0.8)
    ax.vlines(cols[near], layers[near, 0], layers[near, -1], color="#2a5f9e", lw=0.8)
    ax.annotate("0.2 mm", (50.0, 0.0), (50.25, 0.0), va="center", fontsize=9.5)
    ax.set(xlim=(45.4, 50.9), ylim=(-0.72, 0.72), xlabel="mm")
    ax.set_yticks([])
    ax.grid(False)
    ax.spines["left"].set_visible(False)
    ax.legend(loc="upper right", fontsize=8.8, bbox_to_anchor=(1.0, 1.02))
    ax.set_title("Trailing edge, blunted so the bricks keep a thickness")
    ps.save(fig, "wing-and-mesh.png")


def draw_panel():
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.5, 3.9), width_ratios=[1.75, 1], constrained_layout=True)
    p = Panel(0.05, 0.20)
    for i in range(p.nchord + 1):
        a.plot([0, 200], [i * 50 / p.nchord] * 2, color=ps.BLUE, lw=0.9)
    for j in range(p.nspan + 1):
        a.plot([j * 200 / p.nspan] * 2, [0, 50], color=ps.BLUE, lw=0.9)
    pts = wp.medium()["xyz"][wp.spline_points()]
    a.plot(1e3 * pts[:, 1], 1e3 * pts[:, 0], ".", ms=2.6, color=ps.MUTED, label="625 points where the spline holds the panel to the wing")
    half = 1e3 * p.dy / 2
    a.hlines(1e3 * p.x_load, 1e3 * p.y - half + 1.4, 1e3 * p.y + half - 1.4, color=ps.ORANGE, lw=1.6,
             label="doublet line: where the box carries its load")
    a.plot(1e3 * p.y, 1e3 * p.x_wash, "x", ms=5, mew=1.5, color=ps.INK, label="where the air must follow the surface")
    a.axvspan(-7, 0, color="#ecebe4", lw=0)
    a.vlines(0, 0, 50, color=ps.INK2, lw=2)
    a.text(-3.5, 25, "wall, acting as a mirror", rotation=90, ha="center", va="center", fontsize=8.5, color=ps.INK2)
    a.annotate("", (212, 34), (212, 12), arrowprops=dict(arrowstyle="-|>", color=ps.INK2, lw=1.4))
    a.text(212, 8, "air", ha="center", fontsize=9, color=ps.INK2)
    a.set_anchor("N")
    a.set(aspect="equal", xlim=(-7, 219), ylim=(52, -2), xlabel="span [mm]", ylabel="chord [mm]")
    a.grid(False)
    a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.24), fontsize=8.8, ncol=1, handletextpad=0.6)
    a.set_title("80 boxes: 8 along the chord, 10 along the span")

    for name, runs in flutter.curves().items():
        v, k = [], []
        for (_, vs, _, f, _), (lo, hi) in zip(runs, ((0, 86), (86, 121), (121, 161))):
            keep = (vs > lo) & (vs < hi) & (f > 0)
            v, k = np.r_[v, vs[keep]], np.r_[k, np.pi * f[keep] * 0.05 / vs[keep]]
        b.semilogy(v, k, color=ps.MODE[name], lw=1.8)
    high = f06.flutter("f1_lowspeed_m015.f06")
    b.semilogy(high[6]["V"], high[6]["k"], color=ps.MUTED, lw=1.4)
    b.hlines(K_LIST, 15, 160, color=ps.GRID, lw=0.8, zorder=0)
    b.text(26, 3.7, "second torsion", fontsize=8.8, color=ps.INK2)
    b.text(47, 0.60, "torsion", fontsize=8.8, color=ps.INK2)
    b.text(29, 0.175, "second bending", fontsize=8.8, color=ps.INK2)
    b.text(46, 0.066, "first bending", fontsize=8.8, color=ps.INK2)
    flutter_point = next(c for c in flutter.points() if c["kind"] == "flutter")
    b.plot(flutter_point["V"], flutter_point["k"], "o", ms=8, mfc=ps.SURFACE, mec=ps.INK, mew=1.8, zorder=6)
    b.annotate(f"flutter, k = {flutter_point['k']:.3f}", (flutter_point["V"], flutter_point["k"]), (14, 16),
               textcoords="offset points", fontsize=9)
    b.set(xlim=(15, 160), ylim=(0.008, 6), xlabel="airspeed [m/s]", ylabel="reduced frequency k = ωc / 2V")
    b.grid(axis="y", visible=False)
    b.set_title("The k values on the decks (lines) cover the modes")
    ps.save(fig, "aero-panel.png")


def main():
    s = section()
    mass = 1140 * s["A"] * 0.20
    ps.write_csv("wing.csv", ["quantity", "value", "unit"], [
        ("chord", 0.05, "m"), ("span", 0.20, "m"), ("section area", s["A"], "m^2"), ("mass", mass, "kg"),
        ("centroid from leading edge", s["x_cg"] / 0.05, "chord"), ("second moment of area I", s["I"], "m^4"),
        ("torsion constant J", s["J"], "m^4"), ("bending stiffness EI", 2.0e9 * s["I"], "N m^2"),
        ("torsion stiffness GJ", 2.0e9 / 2.7 * s["J"], "N m^2")])
    draw_wing()
    draw_panel()


if __name__ == "__main__":
    main()
