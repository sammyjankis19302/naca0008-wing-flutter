"""How good are the neural networks? Every score here is on cases they never saw in training.

Writes results/network.csv, figures/network-sections.png, figures/network-scores.png,
figures/network-unsteady.png, figures/pressure-shapes.png, figures/solver-checks.png
"""
import numpy as np

import plotstyle as ps
from aeroml import networks, panel, sections, train, vortex
from plotstyle import plt

K_FLUTTER = 0.187
UNSEEN = [("NACA 0008", (0.0, 0.4, 0.08), 2.0, 0.30), ("NACA 4415", (0.04, 0.4, 0.15), 6.0, 0.20),
          ("1.5 % camber, 10 % thick", (0.015, 0.3, 0.10), -2.0, 0.40)]


def steady_scores():
    test = np.load(train.TRAINING / "steady_test.npz")
    truth, x = test["Y"], test["x_st"]
    force = panel.normal_force(truth, x)
    out = {}
    for kind in ("field", "rom"):
        net = networks.Net(f"steady_{kind}")
        guess = net(test["X"])
        out[kind] = {"weights": net.size, "cp_rmse": float(np.sqrt(((guess - truth) ** 2).mean())), "cp": guess,
                     "cn": panel.normal_force(guess, x),
                     "cn_rmse": float(np.sqrt(((panel.normal_force(guess, x) - force) ** 2).mean()))}
    w = networks.Net("steady_rom").w
    best = w["mean"] + ((truth - w["mean"]) @ w["modes"].T) @ w["modes"]
    out["rom"]["floor"] = float(np.sqrt(((best - truth) ** 2).mean()))
    out["rom"]["shapes"] = len(w["modes"])
    return test, force, out


def unsteady_scores():
    test = np.load(train.TRAINING / "unsteady_test.npz")
    out = {}
    for kind in ("field", "rom"):
        model, err = networks.UnsteadyModel(kind), []
        for (k, axis, pitch), cl in zip(test["X"], test["cl"]):
            guess = model.lift(model.predict(k, "pitch" if pitch else "heave", axis)[0])
            err.append(abs(guess - cl) / abs(cl))
        out[kind] = {"weights": model.net.size, "mean": float(np.mean(err)), "max": float(np.max(err))}
    return out


def draw_sections():
    field, rom = networks.SteadyModel("field"), networks.SteadyModel("rom")
    fig, axes = plt.subplots(2, 3, figsize=(12.5, 5.6), height_ratios=[1, 3.2], sharex=True, constrained_layout=True)
    for (name, shape, alpha, mach), top, ax in zip(UNSEEN, *axes):
        xo, yo = sections.outline(*shape)
        a = np.radians(alpha)
        top.fill(xo, yo, fc="#dbe9fa", ec="#2a5f9e", lw=1.1)
        top.annotate("", (-0.02, 0), (-0.02 - 0.16 * np.cos(a), -0.16 * np.sin(a)), arrowprops=dict(arrowstyle="-|>", color=ps.INK2, lw=1.3))
        top.set(aspect="equal", ylim=(-0.09, 0.13))
        top.axis("off")
        top.set_title(f"{name}, {alpha:g}°, Mach {mach:g}")
        truth, _, _ = panel.surface_cp(*shape, alpha, mach)
        for part in (slice(0, 60), slice(60, 120)):
            ax.plot(field.x, truth[part], color=ps.INK, lw=1.3)
        for model, style in ((field, dict(ls="", marker="o", ms=4.5, mfc=ps.SURFACE, mec=ps.BLUE, mew=1.3, markevery=3)),
                             (rom, dict(ls="", marker="x", ms=4.5, color=ps.ORANGE, mew=1.3, markevery=(1, 3)))):
            for side in model.predict(*shape, alpha, mach):
                ax.plot(model.x, side, **style)
        ax.invert_yaxis()
        ax.set(xlabel="chord position", xlim=(-0.2, 1.02))
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    axes[1, 0].set_ylabel("pressure coefficient (suction up)")
    axes[1, 0].legend(handles=[plt.Line2D([], [], color=ps.INK, lw=1.3, label="panel method (the truth here)"),
                               plt.Line2D([], [], ls="", marker="o", ms=5, mfc=ps.SURFACE, mec=ps.BLUE, mew=1.3, label="neural network"),
                               plt.Line2D([], [], ls="", marker="x", ms=5, color=ps.ORANGE, mew=1.3, label="reduced-order model")],
                      loc="lower right", fontsize=9)
    ps.save(fig, "network-sections.png")


def draw_scores(test, force, s):
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.4, 4.3), constrained_layout=True)
    lim = [force.min() - 0.1, force.max() + 0.1]
    a.plot(lim, lim, color=ps.INK, lw=1)
    a.plot(force, s["field"]["cn"], "o", ms=4, mfc="none", mec=ps.BLUE, mew=0.9)
    a.set(xlim=lim, ylim=lim, aspect="equal", xlabel="normal force coefficient, panel method", ylabel="from the network's pressure")
    a.set_title("400 sections it never saw")
    for kind, col, label in (("field", ps.BLUE, "network"), ("rom", ps.ORANGE, "reduced-order model")):
        err = np.sort(np.sqrt(((s[kind]["cp"] - test["Y"]) ** 2).mean(1)))
        b.semilogx(err, np.linspace(0, 100, err.size), color=col, lw=2, label=label)
    b.axvline(s["rom"]["floor"], color=ps.MUTED, lw=1.2, ls=(0, (4, 3)))
    b.text(s["rom"]["floor"] * 1.06, 6, "the best 19 shapes\ncould ever do, on average", fontsize=8.6, color=ps.INK2)
    b.set(ylim=(0, 100), xlabel="error in Cp of one section (rms)", ylabel="share of sections below that error [%]")
    b.set_xticks([0.002, 0.005, 0.01, 0.02, 0.05], ["0.002", "0.005", "0.01", "0.02", "0.05"])
    b.minorticks_off()
    b.legend(loc="center right", fontsize=9)
    b.set_title("How large the errors are")
    ps.save(fig, "network-scores.png")


def draw_unsteady():
    model = networks.UnsteadyModel("field")
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(13, 4.0), width_ratios=[1, 1, 1.15], constrained_layout=True)
    for ax, motion, axis, title in ((a, "pitch", 0.36, "Pitching about 0.36 chord (per radian)"), (b, "heave", 0.25, "Heaving (per chord)")):
        truth, guess = vortex.harmonic(K_FLUTTER, motion, axis), model.predict(K_FLUTTER, motion, axis)[0]
        for part, col, label in ((np.real, ps.BLUE, "in step with the motion"), (np.imag, ps.AQUA, "a quarter cycle ahead")):
            ax.plot(truth["x"], part(truth["dcp"]), color=ps.INK, lw=1.2)
            ax.plot(model.x, part(guess), "o", ms=4.5, mfc=ps.SURFACE, mec=col, mew=1.3, markevery=2, label=label)
        ax.axhline(0, color=ps.AXIS, lw=0.8)
        ax.set(xlabel="chord position", ylim=(-14, 30))
        ax.set_title(title)
    a.set_ylabel("pressure difference dCp")
    a.legend(loc="upper right", fontsize=9, title="network (circles), vortex method (lines)", title_fontsize=8.6)
    k = np.geomspace(0.02, 1.5, 200)
    for motion, col in (("pitch", ps.BLUE), ("heave", ps.AQUA)):
        c.semilogx(k, np.abs(vortex.theodorsen_cl(k, motion)), color=ps.INK, lw=1.2)
        kk = np.geomspace(0.02, 1.5, 22)
        c.semilogx(kk, np.abs(model.lift(model.predict(kk, motion))), "o", ms=5, mfc=ps.SURFACE, mec=col, mew=1.4)
    c.axvline(K_FLUTTER, color=ps.MUTED, lw=1.1, ls=(0, (4, 3)))
    c.text(K_FLUTTER * 1.07, 11.4, "k at flutter", fontsize=8.8, color=ps.INK2)
    c.text(0.024, 6.6, "pitching", fontsize=9, color=ps.INK2)
    c.text(0.05, 1.5, "heaving", fontsize=9, color=ps.INK2)
    c.set(ylim=(0, 12.4), xlabel="reduced frequency k", ylabel="size of the lift coefficient")
    c.set_xticks([0.02, 0.05, 0.1, 0.2, 0.5, 1.0], ["0.02", "0.05", "0.1", "0.2", "0.5", "1"])
    c.set_title("Lift: network against Theodorsen's exact theory")
    ps.save(fig, "network-unsteady.png")


def draw_shapes():
    w = networks.Net("steady_rom").w
    x = sections.stations()
    fig, axes = plt.subplots(1, 5, figsize=(13.5, 3.1), width_ratios=[1.45, 1, 1, 1, 1], constrained_layout=True)
    left = 1 - w["cum_energy"][:30]
    axes[0].semilogy(np.arange(1, 31), left, "o-", ms=3.5, color=ps.BLUE, lw=1.3)
    n = len(w["modes"])
    axes[0].axvline(n, color=ps.MUTED, lw=1.1, ls=(0, (4, 3)))
    axes[0].text(n - 0.6, 0.25, f"{n} shapes keep\n99.999 %", ha="right", va="top", fontsize=8.8, color=ps.INK2)
    axes[0].set(xlabel="number of shapes kept", ylabel="variation left out")
    axes[0].set_title("Few shapes are needed")
    for i, ax in enumerate(axes[1:]):
        m = w["modes"][i] * np.sign(w["modes"][i][np.argmax(np.abs(w["modes"][i]))])
        ax.axhline(0, color=ps.AXIS, lw=0.8)
        ax.plot(x, m[:60], color=ps.BLUE, lw=1.8, label="upper side")
        ax.plot(x, m[60:], color=ps.ORANGE, lw=1.8, label="lower side")
        ax.set(xlabel="chord position", yticks=[])
        ax.set_title(f"Shape {i + 1}")
    axes[1].legend(loc="upper right", fontsize=8.4)
    ps.save(fig, "pressure-shapes.png")


def solver_checks():
    """The two solvers that made the training data, against thin-airfoil theory and Theodorsen."""
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(13, 3.8), constrained_layout=True)
    alpha = np.linspace(-4, 8, 13)
    slopes = {}
    for code, col in (("0008", ps.BLUE), ("0012", ps.ORANGE), ("2412", ps.AQUA)):
        cl = np.array([panel.solve(*sections.parse(code), al)["cl"] for al in alpha])
        slopes[code] = float(np.polyfit(np.radians(alpha), cl, 1)[0])
        a.plot(alpha, cl, "o-", ms=4, lw=1.2, color=col, label=f"NACA {code}: {slopes[code]:.2f} per radian")
    a.plot(alpha, 2 * np.pi * np.radians(alpha), color=ps.INK, lw=1, ls=(0, (4, 3)), label="thin plate: 2π per radian")
    a.set(xlabel="incidence [degrees]", ylabel="lift coefficient")
    a.legend(fontsize=8.6)
    a.set_title("Panel method")
    k = np.geomspace(0.02, 1.5, 14)
    fine = np.geomspace(0.02, 1.5, 200)
    errors = {}
    for motion, col in (("pitch", ps.BLUE), ("heave", ps.AQUA)):
        cl = np.array([vortex.harmonic(v, motion)["cl"] for v in k])
        exact = vortex.theodorsen_cl(k, motion)
        errors[motion] = 100 * np.abs(cl - exact) / np.abs(exact)
        b.semilogx(fine, np.abs(vortex.theodorsen_cl(fine, motion)), color=ps.INK, lw=1.1)
        b.semilogx(k, np.abs(cl), "o", ms=5, mfc=ps.SURFACE, mec=col, mew=1.4, label=f"vortex method, {motion}")
        c.semilogx(k, errors[motion], "o-", ms=4, lw=1.2, color=col, label=motion)
    b.set(xlabel="reduced frequency k", ylabel="size of the lift coefficient")
    b.legend(fontsize=8.8)
    b.set_title("Vortex method against Theodorsen (line)")
    c.set(xlabel="reduced frequency k", ylabel="error in the lift [%]", ylim=(0, 7))
    c.axvline(K_FLUTTER, color=ps.MUTED, lw=1.1, ls=(0, (4, 3)))
    c.text(K_FLUTTER * 1.07, 6.4, "k at flutter", fontsize=8.8, color=ps.INK2)
    c.legend(fontsize=8.8, loc="upper left")
    c.set_title("Its error")
    for ax in (b, c):
        ax.set_xticks([0.02, 0.05, 0.1, 0.2, 0.5, 1.0], ["0.02", "0.05", "0.1", "0.2", "0.5", "1"])
    ps.save(fig, "solver-checks.png")
    return slopes, errors, k


def main():
    test, force, s = steady_scores()
    u = unsteady_scores()
    slopes, errors, k = solver_checks()
    low = k <= 0.3
    rows = [("steady", "network", "weights", s["field"]["weights"]), ("steady", "network", "Cp rms error", s["field"]["cp_rmse"]),
            ("steady", "network", "normal force rms error", s["field"]["cn_rmse"]),
            ("steady", "reduced order", "weights", s["rom"]["weights"]), ("steady", "reduced order", "pressure shapes", s["rom"]["shapes"]),
            ("steady", "reduced order", "Cp rms error", s["rom"]["cp_rmse"]), ("steady", "reduced order", "Cp rms error, best possible", s["rom"]["floor"]),
            ("steady", "reduced order", "normal force rms error", s["rom"]["cn_rmse"])]
    for kind, name in (("field", "network"), ("rom", "reduced order")):
        rows += [("unsteady", name, "weights", u[kind]["weights"]), ("unsteady", name, "lift error, mean %", 100 * u[kind]["mean"]),
                 ("unsteady", name, "lift error, worst %", 100 * u[kind]["max"])]
    rows += [("panel method", f"NACA {c}", "lift slope per rad", v) for c, v in slopes.items()]
    rows += [("vortex method", m, "worst lift error for k <= 0.3, %", float(e[low].max())) for m, e in errors.items()]
    rows += [("vortex method", m, "worst lift error for k <= 1.5, %", float(e.max())) for m, e in errors.items()]
    ps.write_csv("network.csv", ["part", "model", "quantity", "value"], rows, 4)
    draw_sections()
    draw_scores(test, force, s)
    draw_unsteady()
    draw_shapes()


if __name__ == "__main__":
    main()
