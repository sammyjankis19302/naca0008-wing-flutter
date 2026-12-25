"""SOL 146, part 2: shake the wing at every frequency from 0 to 500 Hz, at 80 m/s.

A harmonic force acts at the tip, 0.31 chord. The deck uses 1 lbf (4.448 N); everything here is per
newton, which is fair because the solution is linear. The second run is the same deck with PARAM,Q = 0:
the air is computed but never pushes on the wing, as if the wing stood in a vacuum.

Writes results/shake.csv, results/box_pressures.csv, figures/shake.png, figures/pressure-maps.png
"""
import numpy as np

import f06
import plotstyle as ps
import wingplot as wp
from flutterlab.pk import Wing
from plotstyle import plt

FORCE = 4.448                                             # N, on the DAREA card
SPEED, MACH = 80.0, 0.2351
Q = 0.5 * 1.225 * SPEED ** 2                              # 3,920 Pa, on the PARAM,Q card
AREA = (0.05 / 8) * (0.20 / 10)                           # one box
LEAD, LOADED, TRAIL = 11330, 11364, 11424
DEG = 180 / np.pi                                         # np.degrees does not take complex numbers


def per_newton(name):
    f, w = f06.frequency_response(name)
    return f, 1e3 * w[LOADED] / FORCE, (w[LEAD] - w[TRAIL]) / 0.05 * DEG / FORCE      # mm/N, deg/N


def pressures():
    """(frequency, complex pressure difference on every box [Pa/N])"""
    f, _, load = f06.box_loads("fr80_aero.f06.xz")
    return f, load * Q / AREA / FORCE


def peaks(f, y, lo=5.0, hi=500.0):
    """Peaks of a curve, sharpened by a parabola through the three highest points."""
    out = []
    for i in range(1, len(f) - 1):
        if lo < f[i] < hi and y[i] > y[i - 1] and y[i] >= y[i + 1]:
            shift = 0.5 * (y[i - 1] - y[i + 1]) / (y[i - 1] - 2 * y[i] + y[i + 1])
            out.append((float(f[i] + shift * (f[1] - f[0])), float(y[i])))
    return out


def independent():
    """The same shake test with the solver in flutterlab/, on Nastran's modes."""
    s, pts = wp.shapes(), wp.spline_points()
    wing = Wing(s["freq"], wp.medium()["xyz"][pts, :2], s["modes"][:, pts, 2].T)
    f = np.arange(0, 501.0)
    u = wing.shaken(f, SPEED, MACH, s["modes"][:, wp.row(LOADED), 2])
    w = {g: u @ s["modes"][:, wp.row(g), 2] for g in (LEAD, LOADED, TRAIL)}
    dcp = np.array([wing.box_pressures(max(2 * np.pi * x * wing.b / SPEED, 1e-3), MACH) @ a for x, a in zip(f, u)])
    return f, 1e3 * w[LOADED], (w[LEAD] - w[TRAIL]) / 0.05 * DEG, dcp * Q


def draw_shake(check):
    f, w, t = per_newton("fr80_aero.f06.xz")
    _, w0, t0 = per_newton("fr80_noaero.f06.xz")
    fig, (a, b) = plt.subplots(2, 1, figsize=(10.4, 6.6), sharex=True, constrained_layout=True)
    for ax, air, still, ref in ((a, w, w0, check[1]), (b, t, t0, check[2])):
        ax.semilogy(f, np.abs(still), color=ps.AXIS, lw=1.4, label="no air: nothing takes energy out")
        ax.semilogy(f, np.abs(air), color=ps.BLUE, lw=2.2, label="in the air stream at 80 m/s, Nastran SOL 146")
        ax.semilogy(check[0], np.abs(ref), color=ps.ORANGE, lw=1.2, ls=(0, (4, 3)), label="the same from the independent solver")
    a.set(ylim=(2e-3, 3e3), ylabel="tip height [mm per N]")
    b.set(ylim=(2e-3, 3e2), xlim=(0, 500), ylabel="tip twist [degrees per N]", xlabel="shaking frequency [Hz]")
    for ax, names in ((a, ((18, "first\nbending"), (112, "second\nbending"), (310, "third\nbending"))), (b, ((170, "torsion"),))):
        for x, name in names:
            ax.text(x + 7, ax.get_ylim()[1] * 0.55, name, fontsize=8.8, color=ps.INK2, va="top")
    top = peaks(f, np.abs(t), 130, 160)[0]
    b.annotate(f"with air the torsion peak\nsits at {top[0]:.0f} Hz, not 170", (top[0], top[1]), (196, 6), fontsize=9,
               arrowprops=dict(arrowstyle="-", color=ps.MUTED, lw=0.8))
    a.legend(loc="lower right", fontsize=9, bbox_to_anchor=(1.0, 0.52))
    a.set_title("How far the tip moves")
    b.set_title("How far the tip twists")
    ps.save(fig, "shake.png")


def draw_maps(picks):
    f, dp = pressures()
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 3.9), sharex=True, sharey=True, constrained_layout=True)
    for ax, (hz, text) in zip(axes.ravel(), picks):
        field = np.abs(dp[int(hz)]).reshape(10, 8).T
        im = ax.imshow(field, extent=(0, 200, 50, 0), cmap=ps.AMOUNT, vmin=0, interpolation="nearest")
        ax.set_title(f"{hz:.0f} Hz: {text}")
        ax.grid(False)
        bar = fig.colorbar(im, ax=ax, shrink=0.62, pad=0.015)
        bar.outline.set_visible(False)
        bar.set_label("Pa per N", color=ps.INK2)
    for ax in axes[1]:
        ax.set_xlabel("span [mm]")
    for ax in axes[:, 0]:
        ax.set_ylabel("chord [mm]")
    ps.save(fig, "pressure-maps.png")


def main():
    check = independent()
    f, w, t = per_newton("fr80_aero.f06.xz")
    _, w0, t0 = per_newton("fr80_noaero.f06.xz")
    rows = [(what, case, hz, size) for what, cases in (("tip height, mm/N", ((w, "80 m/s"), (w0, "no air"))),
                                                       ("tip twist, deg/N", ((t, "80 m/s"), (t0, "no air"))))
            for y, case in cases for hz, size in peaks(f, np.abs(y))]
    rows += [("tip height at 0 Hz, mm/N", "80 m/s", 0.0, float(abs(w[0]))), ("tip height at 0 Hz, mm/N", "no air", 0.0, float(abs(w0[0])))]
    ps.write_csv("shake.csv", ["quantity", "case", "peak_Hz", "size"], rows, 4)
    _, dp = pressures()
    names = {1003: "root, 0.31 c", 1006: "root, 0.69 c", 1035: "mid-span, 0.31 c", 1038: "mid-span, 0.69 c",
             1075: "tip, 0.31 c", 1078: "tip, 0.69 c"}
    ps.write_csv("box_pressures.csv", ["box", "where", "peak_Hz", "Pa_per_N"],
                 [(b, n, hz, size) for b, n in names.items() for hz, size in peaks(f, np.abs(dp[:, b - 1001]))], 4)
    for label, ref, nas in (("tip height", check[1], w), ("tip twist", check[2], t)):
        print(f"{label}: the independent solver is within {100 * np.abs(ref - nas).max() / np.abs(nas).max():.1f} % of Nastran's peak at every frequency")
    err = np.linalg.norm(check[3] - dp, axis=1) / np.linalg.norm(dp, axis=1)
    print("box pressures, difference from Nastran: " + ", ".join(f"{100 * err[i]:.1f} % at {i} Hz" for i in (17, 115, 144, 310)))
    print(f"imaginary part of the response without air: {np.abs(w0.imag).max():.1e} mm/N (no damping at all)")
    draw_shake(check)
    draw_maps([(17, "first bending"), (60, "between the resonances"), (115, "second bending"), (144, "torsion")])


if __name__ == "__main__":
    main()
