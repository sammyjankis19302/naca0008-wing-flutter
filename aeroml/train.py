"""Make the training data and train the networks. Needs scikit-learn.

    python -m aeroml.train --steady       about a minute
    python -m aeroml.train --unsteady     about a minute
    python -m aeroml.train --data         also recompute the training data first

The weights in data/networks/ are the ones used in the project: the steady network is the one whose
pressures went to Nastran, so retraining it will give a slightly different network and different loads.
"""
import argparse

import numpy as np

from . import networks, panel, sections, vortex

TRAINING = networks.FOLDER.parent / "training"
RANGES = {"m": (0.0, 0.06), "p": (0.2, 0.6), "t": (0.06, 0.18), "alpha": (-4.0, 8.0), "mach": (0.0, 0.5)}
K_RANGE = (0.02, 1.5)


def steady_data(n, seed):
    """n random sections and flows, a quarter of them symmetric, with their panel-method pressures."""
    rng = np.random.default_rng(seed)
    x = np.column_stack([rng.uniform(*r, n) for r in RANGES.values()])
    x[rng.random(n) < 0.25, 0] = 0.0
    x[x[:, 0] == 0.0, 1] = 0.4
    y, cl, cm = zip(*(panel.surface_cp(*row) for row in x))
    return {"X": x, "Y": np.array(y), "cl": np.array(cl), "cm": np.array(cm), "x_st": sections.stations()}


def unsteady_base(n=120, seed=2):
    """Pitch about the quarter chord, and heave, at n random reduced frequencies."""
    rng = np.random.default_rng(seed)
    k = np.sort(np.exp(rng.uniform(*np.log(K_RANGE), n)))
    pitch, heave = ([vortex.harmonic(v, m) for v in k] for m in ("pitch", "heave"))
    y = [np.concatenate([p["dcp"].real, p["dcp"].imag, h["dcp"].real, h["dcp"].imag]) for p, h in zip(pitch, heave)]
    return {"k": k, "Y": np.array(y), "x_st": pitch[0]["x"]}


def unsteady_test(n=30, seed=11):
    """n pitching motions about random axes and n heaving ones, at new random frequencies."""
    rng = np.random.default_rng(seed)
    rows, y, cl = [], [], []
    for motion in ("pitch", "heave"):
        ks = np.exp(rng.uniform(*np.log(K_RANGE), n))
        axes = rng.uniform(0, 1, n) if motion == "pitch" else np.full(n, 0.25)
        for k, axis in zip(ks, axes):
            r = vortex.harmonic(k, motion, axis)
            rows.append([k, axis, motion == "pitch"])
            y.append(r["dcp"])
            cl.append(r["cl"])
    return {"X": np.array(rows, float), "dcp": np.array(y), "cl": np.array(cl)}


def fit(x, y, hidden, seed=0):
    from sklearn.neural_network import MLPRegressor
    net = MLPRegressor(hidden_layer_sizes=hidden, activation="tanh", learning_rate_init=2e-3, alpha=1e-6,
                       batch_size=64, max_iter=3000, early_stopping=True, validation_fraction=0.1,
                       n_iter_no_change=40, tol=1e-7, random_state=seed)
    net.fit(x, y)
    return {**{f"W{i}": c for i, c in enumerate(net.coefs_)}, **{f"b{i}": c for i, c in enumerate(net.intercepts_)}}


def train_field(name, x, y, hidden, **extra):
    """One network from the inputs straight to every pressure."""
    scale = {"x_mean": x.mean(0), "x_scale": x.std(0), "y_mean": y.mean(0), "y_scale": y.std(0)}
    w = fit((x - scale["x_mean"]) / scale["x_scale"], (y - scale["y_mean"]) / scale["y_scale"], hidden)
    np.savez_compressed(networks.FOLDER / f"{name}.npz", **w, **scale, **extra)


def train_rom(name, x, y, hidden, r=None, energy=0.99999, **extra):
    """POD first, then a network for the amplitudes of the r strongest pressure shapes.

    All amplitudes share one scale. Scaling each to order one would make the network work as hard on a
    shape that hardly matters as on the first.
    """
    mean = y.mean(0)
    _, s, vt = np.linalg.svd(y - mean, full_matrices=False)
    share = np.cumsum(s ** 2) / np.sum(s ** 2)
    modes = vt[:r or int(np.searchsorted(share, energy) + 1)]
    amp = (y - mean) @ modes.T
    scale = {"x_mean": x.mean(0), "x_scale": x.std(0), "a_scale": amp[:, 0].std()}
    w = fit((x - scale["x_mean"]) / scale["x_scale"], amp / scale["a_scale"], hidden)
    np.savez_compressed(networks.FOLDER / f"{name}.npz", **w, **scale, mean=mean, modes=modes, cum_energy=share, **extra)


def main():
    ask = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for name in ("steady", "unsteady", "data"):
        ask.add_argument(f"--{name}", action="store_true")
    todo = ask.parse_args()
    if todo.steady:
        if todo.data:
            np.savez(TRAINING / "steady_train.npz", **steady_data(3000, 0))
            np.savez(TRAINING / "steady_test.npz", **steady_data(400, 7))
        d = np.load(TRAINING / "steady_train.npz")
        train_field("steady_field", d["X"], d["Y"], (128, 128, 128))
        train_rom("steady_rom", d["X"], d["Y"], (96, 96, 96))
    if todo.unsteady:
        if todo.data:
            np.savez(TRAINING / "unsteady_train.npz", **unsteady_base())
            np.savez(TRAINING / "unsteady_test.npz", **unsteady_test())
        d = np.load(TRAINING / "unsteady_train.npz")
        x, n = np.log(d["k"])[:, None], len(d["x_st"])
        y = d["Y"] / networks.growth(d["k"], n)
        train_field("unsteady_field", x, y, (64, 64, 64), x_st=d["x_st"])
        train_rom("unsteady_rom", x, y, (64, 64, 64), r=6, x_st=d["x_st"])


if __name__ == "__main__":
    main()
