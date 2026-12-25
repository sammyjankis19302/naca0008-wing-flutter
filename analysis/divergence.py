"""Why this wing has no divergence speed.

A straight wing is expected to have one. The lift acts at the quarter chord, ahead of the axis the wing twists
about, so lift makes twist, twist makes lift, and at some airspeed the wing can no longer hold it.

But a solid wing that bends up also arches along its chord, like a bent eraser: Poisson's effect. The arch makes
lift too, at mid-chord. That is behind the axis, so it turns the nose down.

This script measures the arching on Nastran's own mode, then takes it away in two ways: from the mode shapes, and
from the nylon itself. Both ways the divergence speed comes back.

Writes results/divergence.csv, results/arching.csv, figures/why-no-divergence.png
"""
import numpy as np

import plotstyle as ps
import wingplot as wp
from flutterlab.pk import Wing
from flutterlab.strip import StripWing, straight_sections
from plotstyle import plt
from wingfe import hexfe
from wingfe.naca import half_thickness, section

SOUND, RHO, NYLON = 340.3, 1.225, 0.35
MACHS = np.arange(0, 0.71, 0.05)


def nastran_modes():
    """(frequencies, positions of the 625 spline points, their heights in every mode)"""
    s, pts = wp.shapes(), wp.spline_points()
    return s["freq"], wp.medium()["xyz"][pts, :2], s["modes"][:, pts, 2].T


def twist_axis():
    """Where a lift bends the wing without twisting it, as a fraction of the chord (thin solid section)."""
    x = np.linspace(0, 1, 5001)
    t3 = half_thickness(x) ** 3
    return float((x * t3).sum() / t3.sum())


def by_hand():
    """The textbook formula for a uniform wing with rigid sections: q = pi^2 GJ / (4 L^2 c e a), as a speed."""
    gj, e, lift_slope = 2.0e9 / 2.7 * section()["J"], (twist_axis() - 0.25) * 0.05, 2 * np.pi
    return float(np.sqrt(2 / RHO * np.pi ** 2 * gj / (4 * 0.20 ** 2 * 0.05 * e * lift_slope)))


def arching():
    """[(y, chordwise curvature / spanwise curvature)] in Nastran's first bending mode, away from both ends."""
    _, xy, w = nastran_modes()
    ys = np.unique(np.round(xy[:, 1], 6))
    slices = [np.flatnonzero(np.isclose(xy[:, 1], y, atol=1e-6)) for y in ys]
    inner = [k[(xy[k, 0] > 0.005) & (xy[k, 0] < 0.045)] for k in slices]
    middle = np.array([w[k[np.argmin(abs(xy[k, 0] - 0.025))], 0] for k in slices])
    rows = []
    for i in range(4, len(ys) - 4):
        chordwise = 2 * np.polyfit(xy[inner[i], 0], w[inner[i], 0], 2)[0]
        spanwise = 2 * np.polyfit(ys[i - 2:i + 3], middle[i - 2:i + 3], 2)[0]
        rows.append((round(1e3 * float(ys[i]), 2), float(chordwise / spanwise)))
    return rows


def divergence_speed(wing):
    """The divergence speed at its own Mach number, or None if there is none."""
    v = 100.0
    for _ in range(60):
        q = wing.divergence(v / SOUND)
        if not q:
            return None
        old, v = v, float(np.sqrt(2 * q[0] / RHO))
        if abs(v - old) < 1e-6:
            break
    return v


def nylon_with(poisson, mesh="coarse"):
    """The wing made of a nylon with this Poisson's ratio, from the independent finite elements.

    A few natural modes are not enough for this question: a steady load can bend the wing into shapes that they
    do not add up to. So the eigenvectors of the wing's complete flexibility take the place of the modes, and
    nothing is left out. The coarse mesh takes two seconds, the medium one half a minute.
    """
    deck = hexfe.read_deck(ps.ROOT / f"nastran/mesh/wing_{mesh}.bdf")
    corners = np.unique(deck["elements"][:, :8])
    corners = corners[abs(deck["xyz"][corners, 2]) < 1e-9]
    held = np.isin(corners, deck["fixed"])
    flex = hexfe.flexibility(deck, corners[~held], poisson)
    size, shapes = np.linalg.eigh(0.5 * (flex + flex.T))
    motion = np.zeros((corners.size, size.size))
    motion[~held] = shapes
    return Wing(1 / (2 * np.pi * np.sqrt(size)), deck["xyz"][corners, :2], motion)


def poisson_sweep():
    """[(Poisson's ratio, divergence speed or None)], closing in on the value where it disappears."""
    rows = [(c, divergence_speed(nylon_with(c))) for c in (0.0, 0.05, 0.10, 0.15, 0.20)]
    low, high = 0.20, 0.30
    for _ in range(5):
        c = 0.5 * (low + high)
        v = divergence_speed(nylon_with(c))
        rows.append((c, v))
        low, high = (c, high) if v else (low, c)
    rows.append((NYLON, divergence_speed(nylon_with(NYLON))))
    return sorted(rows)


def draw(sweep, axis, speed):
    freq, xy, w = nastran_modes()
    fig, (frame, b, c) = plt.subplots(1, 3, figsize=(13.4, 4.1), width_ratios=[1.25, 1, 1], constrained_layout=True)

    frame.axis("off")
    frame.set_title("Bent upwards, the section arches (drawn larger)")
    a = frame.inset_axes([0, 0, 1, 1])
    here = np.flatnonzero(np.isclose(xy[:, 1], 0.10, atol=1e-6))
    here = here[np.argsort(xy[here, 0])]
    arch = w[here, 0] - straight_sections(xy, w, 0.025)[3][here, 0]
    x = 0.5 * (1 - np.cos(np.linspace(0, np.pi, 80)))
    bow = np.interp(50 * x, 1e3 * xy[here, 0], arch / np.ptp(arch) * 5.0)
    half = 50 * half_thickness(x)
    a.plot(np.r_[50 * x, 50 * x[::-1]], np.r_[half, -half[::-1]], color=ps.MUTED, lw=1, ls=(0, (4, 3)))
    a.fill(np.r_[50 * x, 50 * x[::-1]], np.r_[bow + half, (bow - half)[::-1]], fc="#dbe9fa", ec="#2a5f9e", lw=1.3)
    level = float(np.interp(50 * axis, 50 * x, bow))
    a.plot(50 * axis, level, "o", ms=10, mfc=ps.SURFACE, mec=ps.INK, mew=1.6, zorder=6)
    a.plot(50 * axis, level, "o", ms=3, color=ps.INK, zorder=7)
    a.annotate("the axis it twists about", (50 * axis, level - 0.9), (50 * axis, -8.4), ha="center", fontsize=9,
               arrowprops=dict(arrowstyle="-", color=ps.MUTED, lw=0.8))
    for at, colour, text, side in ((12.5, ps.ORANGE, "lift from the twist:\nahead of the axis,\nturns the nose up", -1),
                                   (25.0, ps.BLUE, "lift from the arch:\nbehind the axis,\nturns the nose down", 1)):
        foot = float(np.interp(at, 50 * x, bow + half)) + 0.4
        a.annotate("", (at, foot + 8.5), (at, foot), arrowprops=dict(arrowstyle="-|>", color=colour, lw=2.6, mutation_scale=16))
        a.text(at + 1.4 * side, foot + 8.7, text, ha="right" if side < 0 else "left", va="top", fontsize=9)
    a.annotate("", (-1.5, 0), (-10, 0), arrowprops=dict(arrowstyle="-|>", color=ps.INK2, lw=1.4))
    a.text(-10.5, 0, "air", ha="right", va="center", fontsize=9, color=ps.INK2)
    a.set(aspect="equal", xlim=(-15, 53), ylim=(-10, 15))
    a.axis("off")

    v = np.arange(2, 200.1, 1.0)
    tips = [int(np.flatnonzero(np.isclose(xy[:, 1], 0.20) & np.isclose(xy[:, 0], end, atol=2e-4))[0])
            for end in (xy[:, 0].min(), xy[:, 0].max())]
    for shapes, colour in ((straight_sections(xy, w, 0.025)[3], ps.ORANGE), (w, ps.BLUE)):
        wing = Wing(freq, xy, shapes)
        slope = (shapes[tips[0]] - shapes[tips[1]]) / np.ptp(xy[tips, 0])
        twist = np.array([slope @ wing.held_at(1.0, s, s / SOUND) for s in v])
        b.plot(v, np.where((twist > 0) & (twist < 12), twist, np.nan), color=colour, lw=2.2)
    b.axvline(speed, color=ps.ORANGE, lw=1, ls=(0, (3, 3)))
    b.text(137, 5.4, "sections kept\nstraight", ha="right", va="top", fontsize=9.5)
    b.text(198, 2.6, "the wing\nas it is", ha="right", va="bottom", fontsize=9.5)
    b.set(xlim=(0, 200), ylim=(0, 8), xlabel="airspeed [m/s]", ylabel="tip twist per degree of incidence [degrees]")
    b.set_title(f"Straight sections would diverge at {speed:.0f} m/s")

    ends = [(p, s) for p, s in sweep if s]
    limit = 0.5 * (max(p for p, s in ends) + min(p for p, s in sweep if not s))
    c.axvspan(limit, 0.42, color=ps.BLUE, alpha=0.07, lw=0)
    c.plot(*zip(*ends), "-", color=ps.ORANGE, lw=2.2)
    c.plot(*zip(*ends), "o", ms=6, mfc=ps.SURFACE, mec=ps.ORANGE, mew=1.6)
    c.text(0.5 * (limit + NYLON), 212, "no\ndivergence\nspeed", ha="center", va="top", fontsize=9.5)
    c.axvline(NYLON, color=ps.BLUE, lw=1.6)
    c.text(NYLON + 0.006, 156, "nylon", fontsize=9.5)
    c.set(xlim=(0, 0.42), ylim=(150, 216), xlabel="Poisson's ratio of the material", ylabel="divergence speed [m/s]")
    c.set_xticks([0, 0.1, 0.2, 0.3, 0.4], ["0", "0.1", "0.2", "0.3", "0.4"])
    c.set_title(f"It disappears near a Poisson's ratio of {limit:.2f}")
    ps.save(fig, "why-no-divergence.png")


def main():
    bow = arching()
    ps.write_csv("arching.csv", ["y_mm", "chordwise_over_spanwise_curvature"], bow, 4)
    middle = next(r for y, r in bow if y == 100)
    print(f"at mid-span the section arches {middle:.3f} times as much as the span bends; nylon's Poisson's ratio is {NYLON}")
    freq, xy, w = nastran_modes()
    real, straight = Wing(freq, xy, w), Wing(freq, xy, straight_sections(xy, w, 0.025)[3])
    strip = StripWing(freq, xy, w)                        # incompressible, so no Mach number to match
    sweep = poisson_sweep()
    speed = divergence_speed(straight)
    assert not any(real.divergence(m) for m in MACHS)
    rows = [("textbook formula, rigid sections", by_hand()),
            ("strip theory, rigid sections", float(np.sqrt(2 * strip.divergence(0.0)[0] / RHO))),
            ("doublet lattice, sections kept straight", speed),
            ("doublet lattice, the wing as it is, Mach 0 to 0.7", None)]
    rows += [(f"independent finite elements, coarse mesh, Poisson's ratio {p:.4g}", s) for p, s in sweep]
    ps.write_csv("divergence.csv", ["wing", "divergence_mps"], [(name, s or "none") for name, s in rows])
    for name, s in rows:
        print(f"  {name:66s} {f'{s:.1f} m/s' if s else 'none'}")
    axis = twist_axis()
    print(f"the wing twists about {axis:.3f} of the chord; the arch lifts at 0.5")
    draw(sweep, axis, speed)


if __name__ == "__main__":
    main()
