"""SOL 146, part 1: kick the wing in the air stream and watch the motion die out.

The trailing edge of the tip gets a push, a half-sine 0.5 N high and one millisecond long, at 30, 40, 60 and 80 m/s. The frequencies and
damping ratios are identified from the motion and compared with what SOL 145 predicts.

Both solutions use the same modes and the same doublet lattice, so this does not test the aerodynamics.
It tests the stability solution: does the wing really ring the way the p-k eigenvalues say?

Writes results/kick.csv, figures/kick.png, figures/damping-two-ways.png
"""
import numpy as np

import f06
import flutter
import plotstyle as ps
from plotstyle import plt

SPEEDS = (30, 40, 60, 80)
MACH = {30: 0.0882, 40: 0.1175, 60: 0.1763, 80: 0.2351}    # PARAM,MACH on the decks
LEAD, MID, TRAIL = 11330, 11376, 11424                    # tip grids: leading edge, mid-chord, trailing edge
WANTED = {"first bending": (8, 40), "second bending": (90, 135), "torsion": (135, 190)}


def run(v):
    """(time, {grid: height of the tip [m]})"""
    h = f06.history(f"r{v}_sol146_v{v}.f06.xz")
    return h[MID][0], {g: y for g, (_, y) in h.items()}


def ring_modes(t, y, start=0.003, length=0.150, order=14):
    """Eigenvalues p of a freely ringing system, from several measured signals at once.

    The eigensystem realisation algorithm (Juang and Pappa 1985). If the motion is a sum of decaying
    oscillations, the signals shifted by one time step are the old ones times a fixed matrix. That matrix
    comes from two Hankel tables by a least-squares fit, and its eigenvalues are exp(p dt).

    All modes are found together. No filter is needed, so none can blur the damping.
    y: (signals, samples).
    """
    dt = t[1] - t[0]
    y = np.atleast_2d(y)[:, (t >= start - 1e-9) & (t < start + length)]
    n = y.shape[1]
    rows = n // 2
    table = np.array([y[:, i:i + n - rows] for i in range(rows + 1)])
    old, new = table[:-1].reshape(-1, n - rows), table[1:].reshape(-1, n - rows)
    u, s, vt = np.linalg.svd(old, full_matrices=False)
    keep = min(order, int((s > 1e-10 * s[0]).sum()))
    u, s, vt = u[:, :keep], s[:keep], vt[:keep]
    step = (u.T @ new @ vt.T) / np.sqrt(np.outer(s, s))
    p = np.log(np.linalg.eigvals(step).astype(complex)) / dt
    return p[p.imag > 1]


def identify(v):
    """{mode: p} from the kick at one speed."""
    t, h = run(v)
    p = ring_modes(t, np.array([h[LEAD], h[MID], h[TRAIL]]) * 1e3)
    f = p.imag / (2 * np.pi)
    out = {}
    for name, (lo, hi) in WANTED.items():
        inside = p[(f > lo) & (f < hi) & (f06.damping_ratio(p) < 0.6)]
        out[name] = inside[np.argmin(f06.damping_ratio(inside))]
    return out


def predicted(name, v, mach):
    """SOL 145's eigenvalue at this speed and Mach number, between the runs at Mach 0.15 and 0.30.

    The Mach runs overlap at 80 to 90 m/s only; at lower speeds the Mach 0.15 run is used as it is.
    """
    low, high = flutter.curves()[name][:2]
    i = int(np.argmin(np.abs(low[1] - v)))
    if v < 80:
        return low[4][i]
    j = int(np.argmin(np.abs(high[1] - v)))
    share = (mach ** 2 - low[0] ** 2) / (high[0] ** 2 - low[0] ** 2)
    return low[4][i] + share * (high[4][j] - low[4][i])


def draw_kicks():
    fig, axes = plt.subplots(2, 4, figsize=(13, 4.9), sharex=True, sharey="row", constrained_layout=True)
    for i, v in enumerate(SPEEDS):
        t, h = run(v)
        a, b = axes[:, i]
        a.plot(1e3 * t, 1e3 * h[MID], color=ps.BLUE, lw=1.4)
        b.plot(1e3 * t, np.degrees((h[LEAD] - h[TRAIL]) / 0.05), color=ps.AQUA, lw=1.1)
        p = identify(v)["first bending"]
        a.text(0.97, 0.90, f"bending damped {100 * f06.damping_ratio(p):.0f} %", transform=a.transAxes, ha="right", fontsize=9, color=ps.INK2)
        p = identify(v)["torsion"]
        b.text(0.97, 0.90, f"torsion damped {100 * f06.damping_ratio(p):.1f} %", transform=b.transAxes, ha="right", fontsize=9, color=ps.INK2)
        a.set_title(f"{v} m/s")
        b.set_xlabel("time after the kick [ms]")
        for ax in (a, b):
            ax.axhline(0, color=ps.AXIS, lw=0.8)
            ax.set_xlim(0, 200)
    axes[0, 0].set_ylabel("tip height [mm]")
    axes[1, 0].set_ylabel("tip twist [degrees]")
    ps.save(fig, "kick.png")


def draw_comparison(found):
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 4.3), constrained_layout=True)
    curves = flutter.curves()
    for name in WANTED:
        col = ps.MODE[name]
        for m, v, _, f, p in curves[name][:2]:
            keep = (v <= 90)
            style = "-" if m == 0.15 else (0, (3, 2))
            a.plot(v[keep], 100 * f06.damping_ratio(p[keep]), color=col, lw=1.7, ls=style)
            b.plot(v[keep], f[keep], color=col, lw=1.7, ls=style)
        for v in SPEEDS:
            p = found[v][name]
            a.plot(v, 100 * f06.damping_ratio(p), "s", ms=8, mfc=ps.SURFACE, mec=col, mew=1.8, zorder=5)
            b.plot(v, p.imag / (2 * np.pi), "s", ms=8, mfc=ps.SURFACE, mec=col, mew=1.8, zorder=5)
    a.set(yscale="log", ylim=(0.6, 60), xlim=(15, 95), xlabel="airspeed [m/s]", ylabel="damping ratio ζ [%]")
    a.set_yticks([1, 2, 5, 10, 20, 50], ["1", "2", "5", "10", "20", "50"])
    a.minorticks_off()
    b.set(ylim=(0, 185), xlim=(15, 95), xlabel="airspeed [m/s]", ylabel="frequency [Hz]")
    a.text(52, 22, "first bending", color=ps.INK2, ha="right")
    a.text(52, 3.6, "torsion", color=ps.INK2, ha="right")
    a.text(52, 1.55, "second bending", color=ps.INK2)
    b.text(20, 27, "first bending", color=ps.INK2)
    b.text(20, 120, "second bending", color=ps.INK2)
    b.text(20, 175, "torsion", color=ps.INK2)
    a.set_title("Damping")
    b.set_title("Frequency")
    handles = [plt.Line2D([], [], color=ps.MUTED, lw=1.7, label="stability, SOL 145 at Mach 0.15"),
               plt.Line2D([], [], color=ps.MUTED, lw=1.7, ls=(0, (3, 2)), label="stability, SOL 145 at Mach 0.30"),
               plt.Line2D([], [], ls="", marker="s", ms=8, mfc=ps.SURFACE, mec=ps.MUTED, mew=1.8, label="measured on the kicked wing, SOL 146")]
    b.legend(handles=handles, loc="center left", bbox_to_anchor=(0.02, 0.40), fontsize=9)
    ps.save(fig, "damping-two-ways.png")


def main():
    found = {v: identify(v) for v in SPEEDS}
    rows, worst_f, worst_z = [], 0, 0
    for v in SPEEDS:
        for name in WANTED:
            p, q = found[v][name], predicted(name, v, MACH[v])
            f1, f2 = p.imag / (2 * np.pi), q.imag / (2 * np.pi)
            z1, z2 = 100 * f06.damping_ratio(p), 100 * f06.damping_ratio(q)
            rows.append((v, name, float(f1), float(f2), float(z1), float(z2)))
            worst_f, worst_z = max(worst_f, abs(f1 / f2 - 1) * 100), max(worst_z, abs(z1 - z2))
    ps.write_csv("kick.csv", ["V_mps", "mode", "f_kick_Hz", "f_SOL145_Hz", "zeta_kick_pct", "zeta_SOL145_pct"], rows)
    for r in rows:
        print(f"  {r[0]} m/s  {r[1]:15s} {r[2]:7.2f} / {r[3]:7.2f} Hz   {r[4]:6.2f} / {r[5]:6.2f} %")
    print(f"largest difference: {worst_f:.2f} % in frequency, {worst_z:.2f} points in damping ratio")
    draw_kicks()
    draw_comparison(found)


if __name__ == "__main__":
    main()
