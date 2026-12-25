# The Nastran decks

Units are SI throughout: metres, kilograms, seconds, newtons, pascals. X runs along the chord with the flow, Y along the span from the clamped root,
Z through the thickness.

```
mesh/               the wing (three meshes) and the 625 spline points, shared by all decks
sol101_static/      the network's pressure on the skin
sol103_modes/       natural modes on three meshes
sol145_flutter/     seven flutter runs
sol146_response/    four kicks, and two shaking tests
output/             what Nastran printed
```

| deck | what it does | result |
|---|---|---|
| `M0_modal_coarse`, `_medium`, `_fine` | first ten modes on 576, 2,304 and 7,680 bricks | medium is within 0.21 % of fine |
| `F1_lowspeed_M015` | flutter solution, 20–90 m/s, at Mach 0.15 | stable everywhere; damping at low speed |
| **`F2_flutter_M030`** | **80–125 m/s, at Mach 0.30** | **flutter at 102.0 m/s, 121.7 Hz** |
| `F3_torsion_M040` | 115–160 m/s, at Mach 0.40 | stable again at 130.6 m/s; second flutter at 135.3 m/s |
| `F4_divergence_M055` | 160–220 m/s, at Mach 0.55 | no divergence, in spite of the name ([why](../theory/01-why-a-wing-flutters.md#divergence-and-why-there-is-none-here)) |
| `F5_aero20x12_M030` | F2 with 20 × 12 boxes | 102.4 m/s |
| `F6_damping_g002_M030` | F2 with structural damping g = 0.02 | 104.7 m/s |
| `F7_12modes_M030` | F2 with 12 modes instead of 7 (Nastran adds 6 residual shapes to both) | 102.0 m/s |
| `R30`, `R40`, `R60`, `R80` | a push at the trailing edge of the tip, 1 ms long and 0.5 N at its peak, at 30, 40, 60, 80 m/s | [the kick](../README.md#a-kick-sol-146) |
| `FR80_aero` | a force of 1 lbf (4.448 N) at the tip, 0–500 Hz, at 80 m/s | [the shake](../README.md#a-shake-sol-146) |
| `FR80_noaero` | the same with `PARAM,Q,0`: the air does not push back | |
| `wing_pload_V40_a2` | the network's pressure at 40 m/s and 2° | tip deflection 8.96 mm |

## Reading a deck

The mesh is 18,583 lines long and the same in 15 of the 17 decks, so it has its own file and the decks pull it in with `INCLUDE`. What is left fits on one screen.
This is the flutter deck, [`F2_flutter_M030.bdf`](sol145_flutter/F2_flutter_M030.bdf), card by card:

| card | says |
|---|---|
| `SOL 145` | solve for flutter |
| `SPC = 1`, `METHOD = 10`, `FMETHOD = 100` | use clamp 1, mode search 10, flutter setup 100 |
| `EIGRL 10 … 700.0` | find every natural mode up to 700 Hz (there are seven) |
| `AERO … 100.0 .05 1.225 1` | a speed (SOL 146 uses it to turn frequency into k), the reference chord, the air density, and 1 = the root plane is a mirror |
| `CAERO1 1001 … 10 8` | a flat panel, 10 boxes along the span and 8 along the chord; the next line holds its corners and chords |
| `PAERO1 1` | no bodies, just the panel |
| `SET1 2` | the 625 points on the wing that carry the panel |
| `SPLINE1 2001 …` | tie boxes 1001–1080 to those points |
| `MKAERO1` | Mach numbers and reduced frequencies at which to compute the air's answer |
| `FLUTTER 100 PK 1 2 3 L 20` | the p-k method, with density ratios, Mach numbers and speeds from lists 1, 2 and 3 |
| `FLFACT 1`, `2`, `3` | density ratio 1; Mach 0.30; 80 to 125 m/s. The minus sign on 100 asks for the flutter shape there |

On the mesh side, `GRID` is a node, `CHEXA` a brick with 20 nodes, `PSOLID` and `MAT1` make it nylon, and `SPC1 … 123456` holds the root still.

## Running them

```bash
python nastran/expand.py            # writes nastran/expanded/*.bdf, one complete file per deck
```

Then, with MSC Nastran 2024.1 on Windows (Command Prompt):

```
cd nastran\expanded
"C:\Program Files\MSC.Software\MSC_Nastran\2024.1\bin\nast20241.exe" F2_flutter_M030.bdf scr=yes
```

In PowerShell put an ampersand and a space in front of the quoted path. Each run took between 4 and 36 seconds.

The jobs were run from single files, not from the `INCLUDE` form. `expand.py` rebuilds those files, and [`as_run.sha256`](as_run.sha256) holds the fingerprint of every deck as it was run
(comment lines left out). `python nastran/expand.py --check` compares them. The `INCLUDE` form itself has been read with pyNastran, not run in Nastran.

The long lists were written by Python: the mesh and the spline points by [`wingfe/mesh.py`](../wingfe/mesh.py), the pressures by [`aeroml/pressure_load.py`](../aeroml/pressure_load.py).

## The output files

Every job ended normally, with no fatal errors and no warnings. One information message (7555) is in all of them: the bricks along the two edges are only 0.05 mm thick but 8.3 mm long, and that is beyond
the aspect ratio Nastran advises. The mesh study and the independent solver show that it does no harm here.
 The files in `output/` are Nastran's own `.f06` printouts from 9, 10 and 17 December 2026, cut in two ways:

* the licence banner, the news pages and the command lines at the top are gone, and with them the name of the computer;
* in the three modal runs, the pages that repeat the whole deck are gone; in `flutter_gui.f06`, the 9,737 pages of printed mode shapes and clamp forces.

Everything else is as Nastran printed it. The large ones are compressed (`.f06.xz`); `xz -dk file.f06.xz` unpacks them, and the scripts read them as they are.
[`output/originals.sha256`](output/originals.sha256) has the fingerprints of the untouched files.
