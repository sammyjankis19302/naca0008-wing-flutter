"""SOL 101: the network's pressure on the wing's skin, and the wing Nastran bends with it.

NACA 0008 at 2 degrees and 40 m/s. The network gives the pressure, aeroml/pressure_load.py writes it as
1,152 PLOAD4 cards, and Nastran solves for the deflection.

Writes results/static_load.csv, figures/static-load.png
"""
import csv

import numpy as np

import f06
import plotstyle as ps
import wingplot as wp
from aeroml import networks, panel, pressure_load
from plotstyle import plt
from wingfe import mesh

ALPHA, SPEED = 2.0, 40.0


def deck_pressures():
    """{brick: (pressure, first corner grid)} read back from the PLOAD4 cards that Nastran ran."""
    out = {}
    with open(ps.ROOT / "nastran/sol101_static/wing_pload_V40_a2.bdf") as fh:
        for line in fh:
            if line.startswith("PLOAD4"):
                f = [line[8 * i:8 * i + 8].strip() for i in range(9)]
                out[int(f[2])] = float(f[3]), int(f[7])
    return out


def draw(faces, p, disp):
    wing = wp.medium()
    where = {g: i for i, g in enumerate(wing["ids"])}
    u = np.array([disp[g] for g in wing["ids"]])
    fig = plt.figure(figsize=(13, 4.6), constrained_layout=True)
    a, b, c = fig.subplots(1, 3, width_ratios=[1.0, 1.15, 1.15])

    net = networks.SteadyModel()
    truth, _, _ = panel.surface_cp(0, 0.4, 0.08, ALPHA, SPEED / pressure_load.SOUND)
    guess = net.predict(0, 0.4, 0.08, ALPHA, SPEED / pressure_load.SOUND)
    for i, (part, name) in enumerate(((slice(0, 60), "upper side"), (slice(60, 120), "lower side"))):
        a.plot(net.x, truth[part], color=ps.INK, lw=1.2, label="panel method" if i == 0 else None)
        a.plot(net.x, guess[i], "o", ms=4.5, mfc=ps.SURFACE, mec=ps.BLUE, mew=1.3, markevery=3, label="network" if i == 0 else None)
    a.invert_yaxis()
    a.text(0.33, -0.42, "upper side", color=ps.INK2, fontsize=9)
    a.text(0.30, 0.07, "lower side", color=ps.INK2, fontsize=9)
    a.set(xlabel="chord position", ylabel="pressure coefficient (suction up)")
    a.legend(loc="lower right", fontsize=9)
    a.set_title("1. The network predicts the pressure")

    view = wp.View(32, 24)
    quads = np.array([[where[n] for n in ids] for _, _, ids, _ in faces])
    size = 600.0
    colour = ps.UPDOWN(0.5 + 0.5 * np.clip(-p / size, -1, 1))
    ends = np.array([f for f in wing["faces"] if np.ptp(wing["xyz"][f, 1]) < 1e-9])
    view.wall(b)
    view.draw(b, wing["xyz"], np.vstack([colour[:, :3], np.tile([0.80, 0.80, 0.78], (len(ends), 1))]),
              faces=np.vstack([quads, ends]), edge_width=0.15, shade=0.15)
    wp.bare(b)
    b.set_anchor("N")
    b.set_title("2. It goes on 1,152 brick faces")
    scale = plt.cm.ScalarMappable(norm=plt.Normalize(-size, size), cmap=ps.UPDOWN.reversed())
    bar = fig.colorbar(scale, ax=b, orientation="horizontal", shrink=0.7, pad=0.02, ticks=[-600, -300, 0, 300, 600])
    bar.set_label("gauge pressure [Pa]", color=ps.INK2)
    bar.outline.set_visible(False)

    view.wall(c)
    top = 1e3 * u[:, 2].max()
    lift = 1e3 * u[wing["faces"]][:, :, 2].mean(1) / top
    for x in (0.0, 0.05):
        view.line(c, [(x, 0, 0), (x, 0.2, 0)], color=ps.MUTED, lw=0.8, ls=(0, (3, 3)), zorder=2)
    view.line(c, [(0, 0.2, 0), (0.05, 0.2, 0)], color=ps.MUTED, lw=0.8, ls=(0, (3, 3)), zorder=2)
    view.draw(c, wing["xyz"] + 3 * u, ps.AMOUNT(0.05 + 0.85 * lift), edge_width=0.15)
    wp.bare(c)
    c.set_anchor("N")
    c.set_title("3. Nastran bends the wing (drawn 3 times larger)")
    scale = plt.cm.ScalarMappable(norm=plt.Normalize(0, top), cmap=ps.AMOUNT)
    bar = fig.colorbar(scale, ax=c, orientation="horizontal", shrink=0.7, pad=0.02, ticks=[0, 3, 6, 9])
    bar.set_label("upward deflection [mm]", color=ps.INK2)
    bar.outline.set_visible(False)
    ps.save(fig, "static-load.png")


def main():
    faces = pressure_load.skin(mesh.build())
    p = pressure_load.pressures(faces, "0008", ALPHA, SPEED)
    deck = deck_pressures()
    ran = np.array([deck[brick][0] for brick, *_ in faces])
    print(f"the network's pressures against the {len(ran)} cards Nastran ran: largest difference {np.abs(p - ran).max():.1e} Pa")
    disp, reaction = f06.static("wing_pload_v40_a2.f06.xz")
    q = 0.5 * pressure_load.RHO * SPEED ** 2
    cl = panel.surface_cp(0, 0.4, 0.08, ALPHA, SPEED / pressure_load.SOUND)[1]
    with open(ps.RESULTS / "check_static.csv") as fh:
        check = {r["quantity"]: float(r["independent"]) for r in csv.DictReader(fh)}
    tip = np.isclose(wp.medium()["xyz"][:, 1], 0.20)
    w = 1e3 * float(np.mean([disp[g][2] for g in wp.medium()["ids"][tip]]))
    twist = float(np.degrees((disp[11330][2] - disp[11424][2]) / 0.05))
    ps.write_csv("static_load.csv", ["quantity", "Nastran", "check", "what the check is"], [
        ("lift, N", float(-reaction[2]), float(q * 0.05 * 0.20 * cl), "panel method: q S Cl"),
        ("tip deflection, mm", w, check["tip deflection, mm"], "independent finite elements"),
        ("tip twist, deg", twist, check["tip twist, deg"], "independent finite elements")])
    print(f"lift {-reaction[2]:.4f} N, tip deflection {w:.3f} mm, tip twist {twist:.4f} deg")
    draw(faces, p, disp)


if __name__ == "__main__":
    main()
