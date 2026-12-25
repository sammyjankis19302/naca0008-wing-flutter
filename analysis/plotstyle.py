"""Shared figure style (same palette as the other repositories in this portfolio), and shared paths."""
import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
FIG, RESULTS = ROOT / "figures", ROOT / "results"
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))                         # so the scripts run from any folder

BLUE, ORANGE, AQUA, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
INK, INK2, MUTED = "#0b0b0b", "#52514e", "#898781"
GRID, AXIS, SURFACE = "#e1e0d9", "#c3c2b7", "#fcfcfb"
GOOD, WARNING, CRITICAL = "#0ca30c", "#fab219", "#d03b3b"
BLUE_RAMP = ["#86b6ef", "#5598e7", "#2a78d6", "#1c5cab", "#104281", "#0d366b"]

# one colour per mode of the wing, the same in every figure
MODE = {"first bending": BLUE, "second bending": ORANGE, "torsion": AQUA}

# down (blue) - at rest (grey) - up (orange); and nothing (pale) - a lot (dark blue)
UPDOWN = LinearSegmentedColormap.from_list("updown", ["#104281", "#2a78d6", "#9cc3f2", "#e4e3dd", "#f6b394", "#eb6834", "#a83c12"])
AMOUNT = LinearSegmentedColormap.from_list("amount", ["#f1f0ea", "#b9d4f5", "#5598e7", "#1c5cab", "#0d366b"])

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9.5, "axes.titlesize": 10.5, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "axes.linewidth": 0.8,
    "xtick.color": INK2, "ytick.color": INK2, "xtick.major.size": 0, "ytick.major.size": 0, "axes.grid": True,
    "axes.axisbelow": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False,
    "axes.spines.right": False, "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "savefig.facecolor": SURFACE, "legend.frameon": False, "text.color": INK, "axes.titlecolor": INK,
    "lines.linewidth": 1.8,
})


def save(fig, name):
    path = FIG / name
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=170, bbox_inches="tight")
    plt.close(fig)
    print("wrote figures/" + name)


def subtitle(ax, text, y=1.01):
    ax.text(0, y, text, transform=ax.transAxes, color=INK2, fontsize=8.6, va="bottom")


def write_csv(name, header, rows, digits=5):
    """A small results table: numbers rounded to the given significant digits."""
    path = RESULTS / name
    path.parent.mkdir(parents=True, exist_ok=True)

    def show(v):
        return v if isinstance(v, str) else f"{v:.{digits}g}" if isinstance(v, float) else str(v)
    with open(path, "w", newline="") as fh:
        table = csv.writer(fh, lineterminator="\n")
        table.writerow(header)
        table.writerows([show(v) for v in r] for r in rows)
    print("wrote results/" + name)
