"""What the wing does when it flutters, and why the air keeps it going.

The shape is Nastran's own flutter eigenvector (SOL 145, run F2, root 2 at 100 m/s, g = -0.020:
just below the flutter speed, where the deck asks for it). The energy maps come from the solver in flutterlab/.

Writes results/flutter_mode.csv, results/flutter_phase.csv, figures/flutter-mode.gif, figures/flutter-mode.png, figures/energy.png
"""
import numpy as np
from PIL import Image

import f06
import flutter
import plotstyle as ps
import wingplot as wp
from flutterlab.pk import Wing
from modes import NAMES
from plotstyle import plt
from wingfe.naca import half_thickness

TIP = 0.010                                               # drawn amplitude at the tip, mid-chord [m]


def flutter_shape():
    """(complex shape scaled to 10 mm at the tip mid-chord, tip height, tip twist) as phasors."""
    u = wp.shapes()["flutter"]
    lead, mid, trail = (u[wp.row(g), 2] for g in (11330, 11376, 11424))
    scale = TIP / mid
    return u * scale, mid * scale, (lead - trail) * scale / 0.05


def participation():
    """Complex share of every natural mode, with second bending as the reference and fixed signs."""
    p, speed, q = f06.flutter_vectors("f2_flutter_m030.f06")[1]
    s = wp.shapes()
    fit = np.linalg.lstsq(s["modes"].reshape(7, -1).T.astype(complex), s["flutter"].ravel(), rcond=None)[0]
    fit = fit / fit[1]
    assert np.allclose(np.abs(fit[:3]), np.abs(q[:3] / q[1]), atol=2e-3)   # the .f06 and the .op2 agree
    return p, speed, fit


def phase_along_the_span():
    """Height at mid-chord and twist of every slice, relative to the height of the tip."""
    u, xyz = wp.shapes()["flutter"][:, 2], wp.medium()["xyz"]
    u = u / u[wp.row(11376)]
    rows = []
    middle = np.isclose(xyz[:, 2], 0, atol=1e-9)
    for y in np.unique(np.round(xyz[middle, 1], 6))[1:]:
        k = np.flatnonzero(middle & np.isclose(xyz[:, 1], y, atol=1e-6))
        line = np.c_[np.ones(k.size), 0.025 - xyz[k, 0]].astype(complex)
        h, a = np.linalg.lstsq(line, u[k], rcond=None)[0]
        rows.append((round(1e3 * float(y), 2), float(abs(h)), float(np.degrees(np.angle(h))), float(np.degrees(np.angle(a))),
                     float(np.degrees(np.angle(a / h)))))
    ps.write_csv("flutter_phase.csv", ["y_mm", "height_over_tip_height", "height_phase_deg", "twist_phase_deg", "twist_ahead_of_height_deg"], rows, 4)


def section_outline(n=60):
    x = 0.5 * (1 - np.cos(np.linspace(0, np.pi, n)))
    z = half_thickness(x)
    return np.r_[x, x[::-1]] * 0.05 - 0.025, np.r_[z, -z[::-1]] * 0.05


def draw_gif(frames=40):
    u, height, twist = flutter_shape()
    wing, view = wp.medium(), wp.View(32, 24)
    sx, sz = section_outline()
    phase = np.linspace(0, 2 * np.pi, frames, endpoint=False)
    fine = np.linspace(0, 2 * np.pi, 200)
    pictures = []
    for t in phase:
        now = np.real(u * np.exp(1j * t))
        fig = plt.figure(figsize=(9.6, 5.0), dpi=100)
        ax = fig.add_axes([0.0, 0.0, 0.66, 0.93])
        view.wall(ax)
        colour = ps.UPDOWN(0.5 + 0.5 * now[wing["faces"]][:, :, 2].mean(1) / 0.0155)
        view.draw(ax, wing["xyz"] + now, colour, edge_width=0.2)
        for y in (0.06, 0.11, 0.16):
            view.flow(ax, (-0.072, y, 0), 0.036, "air" if y == 0.11 else None)
        wp.bare(ax)
        ax.set(xlim=(-0.075, 0.186), ylim=(-0.115, 0.085))
        fig.text(0.025, 0.93, "Flutter", fontsize=17, fontweight="bold")
        fig.text(0.025, 0.885, "102 m/s: the wing bends and twists together, 122 times a second", fontsize=10.5, color=ps.INK2)

        tip = fig.add_axes([0.66, 0.50, 0.33, 0.34])
        z, a = np.real(height * np.exp(1j * t)), np.real(twist * np.exp(1j * t))
        tip.axhline(0, color=ps.AXIS, lw=0.8, ls=(0, (3, 3)))
        tip.fill(sx * 1e3, sz * 1e3, fc="none", ec=ps.AXIS, lw=0.8)
        tip.fill((sx * np.cos(a) + sz * np.sin(a)) * 1e3, (z - sx * np.sin(a) + sz * np.cos(a)) * 1e3, fc="#a9cbf2", ec="#2a5f9e", lw=1)
        tip.annotate("", (-29, 0), (-37, 0), arrowprops=dict(arrowstyle="-|>", color=ps.INK2, lw=1.2))
        tip.set(aspect="equal", xlim=(-39, 29), ylim=(-19, 19))
        tip.axis("off")
        tip.set_title("The tip, from the side", fontsize=9.5)

        curve = fig.add_axes([0.70, 0.14, 0.27, 0.27])
        for ph, col, lab in ((height, ps.ORANGE, "height of the tip"), (twist, ps.AQUA, "twist of the tip")):
            y = np.real(ph / abs(ph) * np.exp(1j * fine))
            curve.plot(np.degrees(fine), y, color=col, lw=2, label=lab)
            curve.plot(np.degrees(t), np.real(ph / abs(ph) * np.exp(1j * t)), "o", color=col, ms=7, mec=ps.SURFACE, mew=1.2, zorder=5)
        curve.set(xlim=(0, 360), ylim=(-1.15, 1.15), xticks=[0, 180, 360], xticklabels=["", "one cycle, 8 ms", ""], yticks=[0], yticklabels=[])
        curve.legend(loc="upper center", bbox_to_anchor=(0.5, 1.33), ncol=2, fontsize=8.5, handlelength=1.2, columnspacing=1.2)
        fig.canvas.draw()
        pictures.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3].copy()))
        plt.close(fig)
    palette = pictures[0].quantize(128, method=Image.Quantize.MEDIANCUT)
    small = [p.quantize(palette=palette, dither=Image.Dither.NONE) for p in pictures]
    small[0].save(ps.FIG / "flutter-mode.gif", save_all=True, append_images=small[1:], duration=40, loop=0, optimize=True)
    print("wrote figures/flutter-mode.gif")


def draw_anatomy():
    p, speed, q = participation()
    _, height, twist = flutter_shape()
    lag = np.degrees(np.angle(height / twist))
    fig = plt.figure(figsize=(13.5, 3.9), constrained_layout=True)
    a, b, c = fig.subplots(1, 3, width_ratios=[0.9, 0.95, 1.75])
    col = [ps.BLUE, ps.ORANGE, ps.AQUA] + [ps.MUTED] * 4
    a.barh(range(7), np.abs(q), color=col, height=0.62)
    for i, v in enumerate(np.abs(q)):
        a.text(v + 0.02, i, f"{v:.2f}" if v > 0.01 else "< 0.01", va="center", fontsize=9)
    a.set(yticks=range(7), yticklabels=NAMES, ylim=(6.6, -0.6), xlim=(0, 1.18), xlabel="share, with second bending = 1")
    a.tick_params(axis="y", labelcolor=ps.INK)
    a.grid(axis="y", visible=False)
    a.set_title("What the flutter mode is made of")

    t = np.linspace(0, 2 * np.pi, 300)
    b.axhline(0, color=ps.AXIS, lw=0.8)
    b.plot(np.degrees(t), np.cos(t), color=ps.ORANGE, lw=2.2)
    b.plot(np.degrees(t), np.cos(t - np.radians(lag)), color=ps.AQUA, lw=2.2)
    b.plot([0, 0], [1, 1.16], color=ps.INK2, lw=0.8, clip_on=False)
    b.plot([lag, lag], [1, 1.16], color=ps.INK2, lw=0.8)
    b.annotate("", (lag, 1.12), (0, 1.12), arrowprops=dict(arrowstyle="<->", color=ps.INK2, lw=1))
    b.text(lag + 8, 1.12, f"{lag:.0f}° later", va="center", fontsize=9)
    b.text(82, -0.14, "tip height", color=ps.INK2, fontsize=9, ha="right")
    b.text(100, 0.62, "tip twist, nose up", color=ps.INK2, fontsize=9)
    b.set(xlim=(0, 360), ylim=(-1.2, 1.3), xticks=[0, 90, 180, 270, 360], xlabel="position in the cycle [degrees]", yticks=[])
    b.set_title("At the tip, the twist lags the height")

    sx, sz = section_outline()
    for i, angle in enumerate(np.arange(0, 360, 45)):
        e = np.exp(1j * np.radians(angle))
        z, tw = np.real(height * e), np.real(twist * e)
        x0, y0 = (i % 4) * 62, -(i // 4) * 46
        c.plot([x0 - 27, x0 + 27], [y0, y0], color=ps.AXIS, lw=0.8, ls=(0, (3, 3)))
        c.fill(x0 + (sx * np.cos(tw) + sz * np.sin(tw)) * 1e3, y0 + (z - sx * np.sin(tw) + sz * np.cos(tw)) * 1e3,
               fc="#a9cbf2", ec="#2a5f9e", lw=1)
        speed_up = -np.sin(np.radians(angle))
        if abs(speed_up) > 0.1:
            c.annotate("", (x0 + 30, y0 + 9 * speed_up), (x0 + 30, y0), arrowprops=dict(arrowstyle="-|>", color=ps.ORANGE, lw=1.6))
        c.text(x0, y0 - 24, f"{angle:.0f}°", ha="center", fontsize=8.5, color=ps.INK2)
    c.set(aspect="equal", xlim=(-32, 222), ylim=(-76, 20))
    c.axis("off")
    c.set_title("The tip section through one cycle (arrow: which way it moves)")
    ps.save(fig, "flutter-mode.png")
    rows = [(NAMES[i], float(abs(q[i])), float(np.degrees(np.angle(q[i])))) for i in range(7)]
    ps.write_csv("flutter_mode.csv", ["mode", "share", "phase_deg"], rows, 4)
    per_mm = np.degrees(abs(twist)) / (abs(height) * 1e3)
    print(f"root at {speed:.0f} m/s, {p.imag / 2 / np.pi:.2f} Hz: {per_mm:.2f} deg of tip twist per mm of tip height, {lag:.1f} deg behind it")


def energy_maps(speeds):
    """Work done by the air on every box in one cycle, over pi omega^2 |u|^2. The total is g."""
    s, pts = wp.shapes(), wp.spline_points()
    wing = Wing(s["freq"], wp.medium()["xyz"][pts, :2], s["modes"][:, pts, 2].T, nspan=20, nchord=12)
    p, vec = wing.roots(np.r_[np.arange(60, speeds[0], 5), speeds], lambda v: v / 340.3, vectors=True)
    out = []
    for v, root, u in zip(speeds, p[-len(speeds):, 1], vec[-len(speeds):, 1]):
        dcp = wing.box_pressures(root.imag * wing.b / v, v / 340.3) @ u
        work = np.pi * 0.5 * wing.rho * v ** 2 * wing.panel.area * np.imag(np.conj(wing.h_load @ u) * dcp)
        out.append((work / (np.pi * root.imag ** 2 * np.vdot(u, u).real), 2 * root.real / root.imag))
    return wing.panel, out


def draw_energy():
    speeds = np.array([80.0, 102.5, 115.0])
    panel, maps = energy_maps(speeds)
    top = max(np.abs(w).max() for w, _ in maps)
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 2.9), sharey=True, constrained_layout=True)
    for ax, v, (w, g) in zip(axes, speeds, maps):
        im = ax.imshow(w.reshape(panel.nspan, panel.nchord).T / top, extent=(0, 200, 50, 0), cmap=ps.UPDOWN, vmin=-1, vmax=1)
        fed, lost = w[w > 0].sum(), -w[w < 0].sum()
        verdict = "it dies out" if g < -0.02 else "it grows" if g > 0.02 else "it just keeps going"
        ax.set_title(f"{v:g} m/s: {verdict}", pad=20)
        ps.subtitle(ax, f"fed in {fed:.3f}, drained {lost:.3f}: g = {w.sum():+.3f}", 1.03)
        ax.set_xlabel("span [mm]")
        ax.grid(False)
        assert abs(w.sum() - g) < 1e-3                    # the energy balance is the damping
        print(f"{v:6.1f} m/s: fed {fed:.4f}, drained {lost:.4f}, total {w.sum():+.4f}; p-k damping g = {g:+.4f}")
    axes[0].set_ylabel("chord [mm]")
    bar = fig.colorbar(im, ax=axes, shrink=0.55, pad=0.01, ticks=[-0.8, 0.8])
    bar.ax.set_yticklabels(["the air takes\nenergy out", "the air puts\nenergy in"], fontsize=9)
    bar.outline.set_visible(False)
    ps.save(fig, "energy.png")


def main():
    phase_along_the_span()
    draw_anatomy()
    draw_energy()
    draw_gif()


if __name__ == "__main__":
    main()
