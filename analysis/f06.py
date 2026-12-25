"""Read the tables this project needs out of MSC Nastran .f06 files.

Every number in the README comes through these functions, so nothing is copied by hand.

    modes(path)            SOL 103/145/146   natural frequencies
    flutter(path)          SOL 145           V, g, f, eigenvalue of every root
    flutter_vectors(path)  SOL 145           flutter eigenvectors (modal participation)
    history(path)          SOL 146           displacement against time
    frequency_response(path)  SOL 146        complex displacement against frequency
    box_loads(path)        SOL 146           complex load on every aerodynamic box
    static(path)           SOL 101           displacements and support reactions

Two conventions that are easy to get wrong
------------------------------------------
* The PK method prints g = 2 Re(p) / Im(p), where p is the eigenvalue. g > 0 grows, g < 0 decays.
  The damping ratio is zeta = -Re(p) / |p|. "zeta = -g/2" is only its small-damping limit.
* FREQUENCY in the flutter table is Im(p) / 2 pi: the *damped* frequency.
"""
import lzma
import re
from pathlib import Path

import numpy as np

OUTPUT = Path(__file__).resolve().parent.parent / "nastran" / "output"

_E = r"([-+]?\d+\.\d*E[-+]\d+)"
_ANY = r"([-+]?\d*\.\d*(?:E[-+]\d+)?)"
_MODE = re.compile(r"^\s*(\d+)\s+(\d+)\s+" + r"\s+".join([_E] * 5) + r"\s*$")
_POINT = re.compile(r"POINT =\s*(\d+)\s+MACH NUMBER =\s*([\d.]+)\s+DENSITY RATIO =\s*" + _E)
_FLUT = re.compile(r"^\s*([\d.]+)\s+" + r"\s+".join([_E] * 6) + r"\s*$")


def _lines(path):
    """Lines of an output file. A bare name is looked up in nastran/output; .xz files are unpacked."""
    path = Path(path)
    if not path.exists():
        path = OUTPUT / path
    opener = lzma.open if path.suffix == ".xz" else open
    with opener(path, "rt", encoding="latin-1") as fh:
        return fh.read().splitlines()


def modes(path):
    """Natural frequencies in Hz, from the first real-eigenvalue table (before residual vectors)."""
    out, inside = [], False
    for line in _lines(path):
        if "R E A L   E I G E N V A L U E S" in line:
            if out:
                break
            inside = True
        elif inside:
            row = _MODE.match(line)
            if row:
                out.append(float(row.group(5)))
            elif out and line.strip() and "MODE" not in line:
                break
    return np.array(out)


def flutter(path):
    """{root: dict(mach, V, g, f, k, p)}, sorted by speed. p is the complex eigenvalue in rad/s."""
    roots, current = {}, None
    for line in _lines(path):
        head = _POINT.search(line)
        if head:
            current = roots.setdefault(int(head.group(1)), {"mach": float(head.group(2)), "rows": []})
            continue
        row = _FLUT.match(line)
        if row and current is not None:
            current["rows"].append([float(x) for x in row.groups()])
    out = {}
    for n, d in roots.items():
        a = np.array(d["rows"])
        a[:, 2] = np.abs(a[:, 2])            # a negative speed only asks Nastran for the eigenvector
        a = a[np.argsort(a[:, 2])]
        out[n] = {"mach": d["mach"], "k": a[:, 0], "V": a[:, 2], "g": a[:, 3], "f": a[:, 4],
                  "p": a[:, 5] + 1j * a[:, 6]}
    return out


def damping_ratio(p):
    """zeta = -Re(p) / |p|. Positive means the motion decays."""
    return -np.real(p) / np.abs(p)


def crossings(roots, noise=1e-6):
    """Every speed at which the damping of a root changes sign.

    Linear interpolation between the two speeds on either side, the same as reading the V-g plot.
    Roots that the flat aerodynamic panel cannot load (chordwise bending) print g of about 1e-13:
    that is round-off, and it is skipped.

    If the root does not oscillate, the change of sign only "looks like divergence". A root's number is a
    label, and between two speeds it can move to another root. That is what happens at 190 m/s in run F4:
    see MISTAKES.md, item 1.
    """
    out = []
    for n, d in roots.items():
        if np.max(np.abs(d["g"])) < noise:
            continue
        for i in range(len(d["V"]) - 1):
            g0, g1 = d["g"][i], d["g"][i + 1]
            if g0 * g1 >= 0:
                continue
            s = -g0 / (g1 - g0)

            def at(q):
                return float(q[i] + s * (q[i + 1] - q[i]))

            still = d["f"][i] < 1e-6 and d["f"][i + 1] < 1e-6
            out.append({"root": n, "V": at(d["V"]), "f": at(d["f"]), "k": at(d["k"]), "mach": d["mach"],
                        "kind": ("looks like divergence" if still else "flutter") if g0 < 0 else "stable again"})
    return sorted(out, key=lambda c: c["V"])


def flutter_vectors(path):
    """[(p, V, q)] where q holds the complex amplitude of every structural mode in that flutter root."""
    lines, out, i = _lines(path), [], 0
    while i < len(lines):
        if "EIGENVECTOR FROM THE" in lines[i] and "PK METHOD" in lines[i]:
            head = re.search(r"EIGENVALUE =\s*" + _E + r"\s+" + _E + r"\s+VELOCITY =\s*" + _E, lines[i + 1])
            re_, im_, v = (float(x) for x in head.groups())
            q, j = [], i + 4
            while j < len(lines):
                row = re.match(r"^\s*" + _E + r"\s+" + _E + r"\s*$", lines[j])
                if not row:
                    break
                q.append(complex(float(row.group(1)), float(row.group(2))))
                j += 1
            out.append((complex(re_, im_), v, np.array(q)))
            i = j
        i += 1
    return out


def history(path, component=3):
    """{grid: (time, displacement)} from the DISPLACEMENT tables printed against time (SORT2)."""
    row = re.compile(r"^\s*([-+]?\d*\.?\d+(?:E[-+]\d+)?)\s+G\s+" + r"\s+".join([_ANY] * 3))
    out, grid = {}, None
    for line in _lines(path):
        head = re.search(r"POINT-ID =\s*(\d+)", line)
        if head:
            grid = int(head.group(1))
            continue
        m = row.match(line)
        if m and grid is not None:
            out.setdefault(grid, {})[float(m.group(1))] = float(m.group(1 + component))
    return {g: (np.array(sorted(d)), np.array([d[t] for t in sorted(d)])) for g, d in out.items()}


def frequency_response(path, component=3):
    """(frequency, {grid: complex displacement}) from COMPLEX DISPLACEMENT VECTOR (REAL/IMAGINARY)."""
    lines, out, freq, inside = _lines(path), {}, None, False
    first = re.compile(r"^0\s+(\d+)\s+G\s+" + r"\s+".join([_ANY] * 3))
    for i, line in enumerate(lines):
        head = re.search(r"FREQUENCY =\s*" + _E, line)
        if head:
            freq = float(head.group(1))
        if "C O M P L E X   D I S P L A C E M E N T" in line:
            inside = True
        elif line.startswith("1"):
            inside = False
        elif inside:
            m = first.match(line)
            if m:
                imag = re.findall(_ANY, lines[i + 1])
                out.setdefault(int(m.group(1)), {})[freq] = complex(float(m.group(1 + component)),
                                                                    float(imag[component - 1]))
    f = np.array(sorted(next(iter(out.values()))))
    return f, {g: np.array([d[x] for x in f]) for g, d in out.items()}


def box_loads(path):
    """(frequency, box ids, loads) from AERODYNAMIC LOADS. loads[i, j] is the complex vertical force on
    box j at frequency i, per unit dynamic pressure, in m^2. Multiply by q / box area for a pressure."""
    row = re.compile(r"^0\s+(\d+)\s+" + r"\s+".join([_E] * 6))
    out, freq, inside = {}, None, False
    for line in _lines(path):
        if "AERODYNAMIC LOADS" in line:
            inside = True
            continue
        if not inside:
            continue
        head = re.search(r"FREQUENCY =\s*" + _E, line)
        if head:
            freq = float(head.group(1))
            continue
        m = row.match(line)
        if m:
            out.setdefault(freq, {})[int(m.group(1))] = complex(float(m.group(6)), float(m.group(7)))
        elif "D I S P L A C E M E N T" in line:
            inside = False
    f = np.array(sorted(out))
    boxes = np.array(sorted(out[f[0]]))
    return f, boxes, np.array([[out[x][b] for b in boxes] for x in f])


def static(path):
    """SOL 101: ({grid: (T1, T2, T3)}, total reaction force (3 components))."""
    row = re.compile(r"^\s*(\d+)\s+G\s+" + r"\s+".join([_ANY] * 3))
    disp, reaction, where = {}, np.zeros(3), None
    for line in _lines(path):
        if "D I S P L A C E M E N T   V E C T O R" in line:
            where = "disp"
        elif "F O R C E S   O F   S I N G L E - P O I N T" in line:
            where = "spc"
        elif line.startswith("1") or "L O A D   V E C T O R" in line:
            where = None
        elif where:
            m = row.match(line)
            if m:
                v = [float(m.group(i)) for i in (2, 3, 4)]
                if where == "disp":
                    disp[int(m.group(1))] = v
                else:
                    reaction += v
    return disp, reaction
