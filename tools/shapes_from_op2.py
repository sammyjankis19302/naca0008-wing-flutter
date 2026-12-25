"""Copy the mode shapes out of Nastran's binary files into data/shapes_medium.npz.

    python tools/shapes_from_op2.py <folder with the .op2 files>

Only needed to rebuild that file: the .op2 files are in the release, and reading them takes pyNastran
(pip install pyNastran). Everything else in this repository works from data/shapes_medium.npz.

    grid      (n,)          grid ids of the medium mesh
    freq      (7,)          natural frequencies, Hz                         SOL 103, m0_modal_medium.op2
    modes     (7, n, 3)     mode shapes, unit generalised mass, 1/sqrt(kg)
    flutter   (n, 3)        complex shape of the flutter root at 100 m/s    SOL 145, f2_flutter_m030.op2
    p         ()            its eigenvalue, rad/s
"""
import sys
from pathlib import Path

import numpy as np
from pyNastran.op2.op2 import read_op2


def main():
    folder = Path(sys.argv[1])
    modal = read_op2(folder / "m0_modal_medium.op2", debug=None).eigenvectors[1]
    flutter = read_op2(folder / "f2_flutter_m030.op2", debug=None).eigenvectors[1]
    grid = modal.node_gridtype[:, 0]
    assert (grid == flutter.node_gridtype[:, 0]).all()
    out = Path(__file__).resolve().parent.parent / "data" / "shapes_medium.npz"
    np.savez_compressed(out, grid=grid.astype(np.int32), freq=np.array(modal.mode_cycles[:7]),
                        modes=modal.data[:7, :, :3].astype(np.float32),
                        flutter=flutter.data[1, :, :3].astype(np.complex64),
                        p=complex(flutter.eigrs[1], flutter.eigis[1]))
    print("wrote", out)


if __name__ == "__main__":
    main()
