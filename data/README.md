# Data

| file | what it is | where it comes from |
|---|---|---|
| `shapes_medium.npz` | the first seven mode shapes on all 11,625 nodes, and the flutter shape at 100 m/s | Nastran's binary files, copied by [`tools/shapes_from_op2.py`](../tools/shapes_from_op2.py) |
| `training/steady_train.npz`, `steady_test.npz` | 3,000 + 400 sections with their pressures | the panel method |
| `training/unsteady_train.npz`, `unsteady_test.npz` | 120 reduced frequencies, and 60 test motions | the vortex method |
| `networks/steady_field.npz`, `steady_rom.npz` | the trained steady networks, as plain arrays | trained in December 2026; the first one made the pressures that Nastran ran |
| `networks/unsteady_field.npz`, `unsteady_rom.npz` | the trained unsteady networks | trained again on 25 December, on corrected data ([why](../MISTAKES.md#9-one-sample-too-many)) |

`python -m aeroml.train --steady --unsteady --data` makes the training data and the networks again. The data come out the same; retrained networks differ slightly from machine to machine.

## In the release (`data-v1`)

[`naca0008-flutter_binary.tar.xz`](https://github.com/sammyjankis19302/naca0008-wing-flutter/releases/download/data-v1/naca0008-flutter_binary.tar.xz) (19 MB, 127 MB unpacked):

| files | what |
|---|---|
| `m0_modal_*.op2`, `f1_…` to `f7_….op2` | modes and flutter runs |
| `r30_…` to `r80_….op2`, `fr80_*.op2` | kicks and shaking tests |
| `wing_pload_v40_a2.op2` | the static load |
| `flutter_gui.db`, `flutter_gui.db.jou` | the Patran database, and the journal of every command that built it |
| `flutter_gui.op2`, `flutter_gui_full.f06` | the run that Patran started, with its complete 40 MB printout |

`.op2` is Nastran's binary format. Patran, HyperView and pyNastran open it. The fingerprints of the files are in [`release.sha256`](release.sha256). With the download in the main folder of this repository:

```bash
tar -xJf naca0008-flutter_binary.tar.xz && cd flutter_binary && sha256sum -c ../data/release.sha256
```
