"""SOL 103: how the wing likes to vibrate, and whether the mesh is fine enough.

Writes results/modes.csv, figures/mode-shapes.png, figures/mesh-convergence.png
"""
import csv

import numpy as np

import f06
import plotstyle as ps
import wingplot as wp
from plotstyle import plt
from wingfe.naca import beam_frequencies

NAMES = ["first bending", "second bending", "first torsion", "chordwise bending", "third bending",
         "second torsion", "fourth bending"]
MESHES = [("coarse", "12 x 4 x 12"), ("medium", "24 x 4 x 24"), ("fine", "32 x 6 x 40")]


def independent_modes():
    """Frequencies from the independent finite elements (written by independent_check.py)."""
    out = {}
    with open(ps.RESULTS / "check_modes.csv") as fh:
        for r in csv.DictReader(fh):
            out.setdefault(r["mesh"], []).append(float(r["f_Hz"]))
    return out


def draw_shapes():
    s, wing = wp.shapes(), wp.medium()
    fig, axes = plt.subplots(2, 3, figsize=(12.5, 6.1), constrained_layout=True)
    view = wp.View(32, 24)
    for ax, m in zip(axes.ravel(), range(6)):
        u = s["modes"][m]
        comp = 0 if m == 3 else 2                         # chordwise bending moves along x, the rest along z
        size = np.abs(u[:, comp]).max()
        colour = ps.UPDOWN(0.5 + 0.5 * u[wing["faces"]][:, :, comp].mean(1) / size)
        view.wall(ax)
        rest = wing["xyz"]
        outline = [wp.row(g) for g in (11330, 11424)]
        view.draw(ax, rest + u * 0.020 / size, colour, edge_width=0.15)
        for x in (0.0, 0.05):                             # the wing at rest, as two edges and the tip
            view.line(ax, [(x, 0, 0), (x, 0.2, 0)], color=ps.MUTED, lw=0.8, ls=(0, (3, 3)), zorder=2)
        view.line(ax, rest[outline], color=ps.MUTED, lw=0.8, ls=(0, (3, 3)), zorder=2)
        wp.bare(ax)
        ax.set(xlim=(-0.075, 0.185), ylim=(-0.088, 0.062))
        ax.text(-0.072, 0.060, f"{s['freq'][m]:.1f} Hz", fontsize=12, fontweight="bold", va="top")
        ax.text(-0.072, 0.0475, NAMES[m], fontsize=10, color=ps.INK2, va="top")
    ps.save(fig, "mode-shapes.png")


def draw_convergence(f, check):
    fig, ax = plt.subplots(figsize=(8.8, 3.7), constrained_layout=True)
    y = np.arange(6)
    ref = f["fine"][:6]
    marks = [("Nastran, coarse mesh", f["coarse"][:6], "o", ps.BLUE_RAMP[0], ps.BLUE_RAMP[0]),
             ("Nastran, medium mesh (used for everything)", f["medium"][:6], "o", ps.BLUE, ps.BLUE),
             ("independent finite elements, medium mesh", np.array(check["medium"][:6]), "D", ps.SURFACE, ps.ORANGE)]
    ax.axvline(0, color=ps.INK, lw=1)
    for label, vals, mark, face, edge in marks:
        ax.plot(100 * (vals / ref - 1), y, mark, ms=8, mfc=face, mec=edge if face == ps.SURFACE else ps.SURFACE,
                mew=1.6, label=label, zorder=4)
    ax.set(yticks=y, yticklabels=[f"{n}\n{v:.1f} Hz" for n, v in zip(NAMES, ref)], ylim=(5.6, -0.6), xlim=(-1.8, 0.6),
           xlabel="difference from Nastran's fine mesh [%]")
    ax.tick_params(axis="y", labelcolor=ps.INK)
    ax.grid(axis="y", visible=False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.36, -0.17), ncol=3, fontsize=9, columnspacing=1.6, handletextpad=0.4)
    ax.set_title("The medium mesh is within 0.25 % of the fine one")
    ps.save(fig, "mesh-convergence.png")


def main():
    f = {m: f06.modes(f"m0_modal_{m}.f06") for m, _ in MESHES}
    check, beam = independent_modes(), beam_frequencies()
    hand = {0: beam[0], 1: beam[1], 2: beam[2]}
    rows = [(i + 1, NAMES[i]) + tuple(float(f[m][i]) for m, _ in MESHES) + (check["medium"][i], float(hand[i]) if i in hand else "")
            for i in range(7)]
    ps.write_csv("modes.csv", ["mode", "name", "coarse_Hz", "medium_Hz", "fine_Hz", "independent_Hz", "beam_theory_Hz"], rows)
    worst = 100 * np.abs(f["medium"][:7] / f["fine"][:7] - 1).max()
    print(f"medium against fine mesh: worst difference {worst:.2f} %")
    print(f"coarse against fine mesh: worst difference {100 * np.abs(f['coarse'][:7] / f['fine'][:7] - 1).max():.2f} %")
    draw_shapes()
    draw_convergence(f, check)


if __name__ == "__main__":
    main()
