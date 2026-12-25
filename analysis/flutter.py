"""SOL 145: at what speed does the wing flutter, and how firm is that number?

Writes results/flutter_points.csv, results/flutter_curves.csv, figures/vg-vf.png, figures/flutter-checks.png,
figures/not-a-divergence.png
"""
import numpy as np

import f06
import plotstyle as ps
from plotstyle import plt

# Each run covers the speeds whose real Mach number is close to the Mach number of its aerodynamics.
BANDS = [("f1_lowspeed_m015.f06", 0.15), ("f2_flutter_m030.f06", 0.30),
         ("f3_torsion_m040.f06", 0.40), ("f4_divergence_m055.f06", 0.55)]
# Nastran numbers the roots afresh in every run. Followed by frequency and damping where the runs
# overlap, roots 2 and 3 change places after the second run.
BRANCH = {"first bending": (1, 1, 1, 1), "second bending": (2, 2, 3, 3), "torsion": (3, 3, 2, 2)}

CHECKS = [("baseline: 10 x 8 boxes, 7 modes", "f2_flutter_m030.f06"),
          ("the same model built by hand in Patran", "flutter_gui.f06"),
          ("12 modes instead of 7", "f7_12modes_m030.f06"),
          ("20 x 12 boxes instead of 10 x 8", "f5_aero20x12_m030.f06"),
          ("structural damping g = 0.02", "f6_damping_g002_m030.f06")]


def curves():
    """{branch: [(mach, V, g, f, p) for each run]}"""
    runs = [(m, f06.flutter(name)) for name, m in BANDS]
    return {b: [(m, r[n]["V"], r[n]["g"], r[n]["f"], r[n]["p"]) for (m, r), n in zip(runs, nums)]
            for b, nums in BRANCH.items()}


def points():
    """The speeds where stability changes, in the four matched-Mach runs."""
    out = []
    for name, _ in BANDS:
        out += [c for c in f06.crossings(f06.flutter(name)) if c["kind"] != "looks like divergence"]
    return out


def two_real_roots():
    """What happens to the fluttering branch near 190 m/s: (last speed it oscillates, first it does not,
    the real roots there). Read directly from the printed eigenvalues."""
    r = f06.flutter("f4_divergence_m055.f06")
    v, osc = r[2]["V"], r[2]["f"] > 0
    i = int(np.flatnonzero(~osc)[0])
    return v[i - 1], v[i], sorted(r[n]["p"][i].real for n in (1, 2)), r[1]["p"][i - 1].real


def draw_vg_vf():
    data, pts = curves(), points()
    fig, (a, b) = plt.subplots(2, 1, figsize=(9.6, 8.2), sharex=True, height_ratios=[1.15, 1], constrained_layout=True)
    for name, runs in data.items():
        col = ps.MODE[name]
        for m, v, g, f, _ in runs:
            osc = f > 0
            a.plot(v[osc], g[osc], "-o", ms=2.8, color=col, lw=1.6)
            b.plot(v[osc], f[osc], "-o", ms=2.8, color=col, lw=1.6)
    a.axhspan(0, 0.42, color=ps.CRITICAL, alpha=0.05, lw=0)
    a.axhline(0, color=ps.INK, lw=1)
    a.text(18, 0.385, "growing: the wing shakes itself apart", color=ps.CRITICAL, fontsize=9)
    a.text(18, -0.425, "dying out: safe", color=ps.INK2, fontsize=9)
    note = {"flutter": "flutter", "stable again": "stable again"}
    place = {102: ((-6, 40), "right"), 131: ((-14, -46), "right"), 135: ((16, 14), "left")}
    for c in pts:
        off, ha = place[round(c["V"])]
        a.plot(c["V"], 0, "o", ms=8, mfc=ps.SURFACE, mec=ps.INK, mew=1.8, zorder=6)
        b.plot(c["V"], c["f"], "o", ms=8, mfc=ps.SURFACE, mec=ps.INK, mew=1.8, zorder=6)
        a.annotate(f"{note[c['kind']]}\n{c['V']:.1f} m/s, {c['f']:.1f} Hz", (c["V"], 0), off, textcoords="offset points",
                   ha=ha, fontsize=9, fontweight="bold" if round(c["V"]) == 102 else "normal",
                   arrowprops=dict(arrowstyle="-", color=ps.MUTED, lw=0.8, shrinkB=5))
    a.set(ylim=(-0.45, 0.42), ylabel="damping g")
    a.text(47, -0.33, "first bending", color=ps.INK2, fontsize=9, ha="right")
    a.text(64, -0.045, "second bending", color=ps.INK2, fontsize=9)
    a.text(52, -0.105, "torsion", color=ps.INK2, fontsize=9)
    a.annotate("first bending leaves the plot:\nthe air damps it very strongly", (56, -0.445), (72, -0.40), fontsize=8.5,
               color=ps.INK2, arrowprops=dict(arrowstyle="-", color=ps.MUTED, lw=0.8))
    b.text(22, 26, "first bending", color=ps.INK2, fontsize=9)
    b.text(22, 98, "second bending", color=ps.INK2, fontsize=9)
    b.text(22, 176, "torsion", color=ps.INK2, fontsize=9)
    b.annotate("the two frequencies meet", (98, 122), (100, 158), fontsize=9, ha="center",
               arrowprops=dict(arrowstyle="-", color=ps.MUTED, lw=0.8))
    last, first, _, _ = two_real_roots()
    b.annotate(f"between {last:.0f} and {first:.0f} m/s it\nstops oscillating and\nsimply runs away", (last, 18), (164, 72),
               fontsize=8.5, color=ps.INK2, arrowprops=dict(arrowstyle="-", color=ps.MUTED, lw=0.8))
    b.set(ylim=(0, 190), xlim=(15, 200), xlabel="airspeed [m/s]", ylabel="frequency [Hz]")
    b.set_title("Their frequencies")
    for (_, m), (lo, hi) in zip(BANDS, ((20, 85), (85, 120), (120, 160), (160, 198))):
        a.text((lo + hi) / 2, 0.435, f"run at Mach {m:.2f}", ha="center", fontsize=8, color=ps.MUTED)
        for ax in (a, b):
            if hi < 190:
                ax.axvline(hi, color=ps.GRID, lw=1, ls=(0, (4, 3)), zorder=0)
    a.set_title("Damping of the three modes that matter", pad=16)
    ps.save(fig, "vg-vf.png")


def draw_checks():
    base = first_flutter("f2_flutter_m030.f06")
    fig, ax = plt.subplots(figsize=(8.6, 3.0), constrained_layout=True)
    for i, (label, name) in enumerate(CHECKS):
        c = first_flutter(name)
        ax.plot([base["V"], c["V"]], [i, i], color=ps.BLUE, lw=1.6)
        ax.plot(c["V"], i, "o", ms=9, color=ps.BLUE, mec=ps.SURFACE, mew=1.5)
        change = 100 * (c["V"] / base["V"] - 1)
        ax.text(c["V"] + 0.12, i - 0.02, f"{c['V']:.2f} m/s at {c['f']:.1f} Hz" + (f"  ({change:+.1f} %)" if abs(change) > 0.02 else ""),
                va="center", fontsize=9)
    ax.axvline(base["V"], color=ps.AXIS, lw=1, zorder=0)
    ax.set(yticks=range(len(CHECKS)), yticklabels=[c[0] for c in CHECKS], xlim=(101, 107), ylim=(len(CHECKS) - 0.5, -0.6),
           xlabel="flutter speed [m/s]")
    ax.tick_params(axis="y", labelcolor=ps.INK)
    ax.grid(axis="y", visible=False)
    ax.set_title("Change the model, and the flutter speed hardly moves")
    ps.save(fig, "flutter-checks.png")


def draw_not_a_divergence():
    """Growth rates of the two roots that look like a divergence in the printed table."""
    r = f06.flutter("f4_divergence_m055.f06")
    v, a, b = r[1]["V"], r[1]["p"].real, r[2]["p"].real
    osc = r[2]["f"] > 0
    fig, ax = plt.subplots(figsize=(8.8, 4.3), constrained_layout=True)
    ax.axhline(0, color=ps.INK, lw=1)
    ax.plot(v[osc], b[osc], "o-", ms=5, color=ps.AQUA, label="the 77 Hz flutter branch, still oscillating")
    ax.plot(v[~osc], a[~osc], "o-", ms=5, mfc=ps.SURFACE, mew=1.5, color=ps.AQUA, lw=1.2)
    ax.plot(v[~osc], b[~osc], "o-", ms=5, mfc=ps.SURFACE, mew=1.5, color=ps.AQUA, lw=1.2, label="its two halves, no longer oscillating")
    ax.plot(v[osc], a[osc], "o-", ms=5, color=ps.BLUE, label="a different root: stable, not oscillating")
    i = int(np.flatnonzero(~osc)[0])
    ax.plot(v[[i - 1, i]], [a[i - 1], a[i]], color=ps.CRITICAL, lw=1.6, ls=(0, (4, 3)), zorder=5)
    zero = v[i - 1] - a[i - 1] * (v[i] - v[i - 1]) / (a[i] - a[i - 1])
    ax.annotate(f"what our script joined up:\n\"divergence at {zero:.1f} m/s\"", (zero + 0.5, 40), (196.5, 80), fontsize=9.5,
                color=ps.CRITICAL, va="center", arrowprops=dict(arrowstyle="-", color=ps.CRITICAL, lw=0.8))
    ax.set(xlim=(158, 222), ylim=(-90, 800), xlabel="airspeed [m/s]", ylabel="growth rate [1/s]   (above zero: grows)")
    ax.legend(loc="upper left", fontsize=9)
    ax.set_title("Nothing passes through zero at 190 m/s")
    ps.save(fig, "not-a-divergence.png")


def first_flutter(name):
    return next(c for c in f06.crossings(f06.flutter(name)) if c["kind"] == "flutter")


def main():
    rows = [("matched-Mach runs", c["mach"], c["kind"], c["V"], c["f"], c["k"], c["V"] / 340.3) for c in points()]
    rows += [(label, c["mach"], c["kind"], c["V"], c["f"], c["k"], c["V"] / 340.3)
             for label, name in CHECKS for c in f06.crossings(f06.flutter(name))]
    ps.write_csv("flutter_points.csv", ["run", "deck_mach", "event", "V_mps", "f_Hz", "k", "true_mach"], rows)
    long = [(b, m, float(v), float(g), float(f), float(p.real), float(p.imag))
            for b, runs in curves().items() for m, vs, gs, fs, ps_ in runs for v, g, f, p in zip(vs, gs, fs, ps_)]
    ps.write_csv("flutter_curves.csv", ["branch", "deck_mach", "V_mps", "g", "f_Hz", "re_p", "im_p"], long)
    hump = f06.flutter("f2_flutter_m030.f06")[2]
    i = int(np.argmax(hump["g"]))
    last, first, two, before = two_real_roots()
    print(f"strongest growth of the first flutter: g = {hump['g'][i]:.4f} at {hump['V'][i]:.1f} m/s")
    print(f"the 77 Hz branch oscillates at {last:.0f} m/s and not at {first:.0f}: two real roots {two[0]:+.1f} and {two[1]:+.1f} 1/s"
          f" (the other real root was {before:+.1f} and never reaches zero)")
    draw_vg_vf()
    draw_checks()
    draw_not_a_divergence()


if __name__ == "__main__":
    main()
