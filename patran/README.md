# The same flutter model, built by hand in Patran

Patran 2024.1 with FlightLoads, 9 December 2026. The case is the one in deck F2: 80 to 125 m/s at Mach 0.30.

<p align="center"><img src="../figures/patran/model-in-patran.jpg" width="88%" alt="The wing in Patran with its flutter roots"></p>

| file | what it is |
|---|---|
| [`flutter_gui.bdf`](flutter_gui.bdf) | the deck Patran wrote and Nastran ran |
| [`journal_excerpt.txt`](journal_excerpt.txt) | the commands behind the clicks, from Patran's own journal |
| [`spline_nodes.txt`](spline_nodes.txt) | the 625 spline points, ready to paste into Patran's node box |
| [`../nastran/output/flutter_gui.f06`](../nastran/output/flutter_gui.f06) | what Nastran printed |
| `flutter_gui.db`, `flutter_gui.db.jou` | the Patran database and its complete journal, in the [release](../data/README.md#in-the-release-data-v1) |

## Step by step

**1. The wing.** *File > New*, a new database. *File > Import*, MSC Nastran input, and pick the medium mesh, [`M0_modal_medium.bdf`](../nastran/sol103_modes/M0_modal_medium.bdf)
(from `nastran/expanded/`, so that it is one file). Patran reports 11,625 nodes, 2,304 elements, one material and one property.

**2. Switch to aeroelasticity.** *Preferences > Analysis*: MSC Nastran, and **Analysis Type: Aeroelasticity**. Until this is set, the FlightLoads button stays grey.

**3. The panel.** *Geometry > Create > Surface > XYZ*: vector `<0.05 0.2 0>`, origin `[0 0 0]`. This is the flat sheet the air will see. In *FlightLoads > Aero Modeling*, create a lifting surface of type *Flat Plate* called `wing` in
the group `wingaero`, from Surface 1, with 10 equal boxes along the span and 8 along the chord. Patran asks about a duplicate surface: yes. It becomes the CAERO1 card.

**4. The spline.** *Aeroelasticity > Aero-Structure Coupling*: *Infinite Plate*, name `wingspl_2001`. Without a number at the end the name is refused. Paste [`spline_nodes.txt`](spline_nodes.txt) as the structural points and pick `wing` as the aerodynamic
surface. The points are the brick corners on the mid-plane, Z = 0.

**5. Reference values.** *Global Data*: half model, reference chord 0.05, span 0.4 (both halves), density 1.225. The next step is refused without them.

**6. Mach and reduced frequency.** *Unsteady Aerodynamics*: a set called `mk_m030` at Mach 0.30, with 20 evenly spaced values of k from 0.01 to 0.5
and 8 more from 0.6 to 5.

**7. The flutter case.** *Analysis*: solution type *Flutter* (SOL 145), modes by Lanczos from 0 to 700 Hz. Subcase `flut_m030`: method PK, Mach 0.30, XZ symmetry *Symmetric* (the wall is a mirror), density ratio 1, and 19 speeds from 80 to 125 m/s in steps of 2.5.
Ask for the mode shape at 100 m/s.

**8. Run.** Patran writes the deck, starts Nastran, and the answer is in the `.f06`.

## Is it the same model?

| | text deck F2 | Patran's deck |
|---|---|---|
| wing | 11,625 nodes, 2,304 bricks | identical, node by node |
| panel | CAERO1, 10 × 8 | CAERO1, 10 × 8 |
| spline | SPLINE1 | SPLINE4 with an AELIST |
| mirror at the root | on the AERO card | `AESYMXZ = Symmetric` in case control |
| Mach and k | 4 Mach numbers × 16 values of k (MKAERO1) | 28 pairs (MKAERO2) |
| **flutter** | **102.025 m/s, 121.654 Hz** | **102.025 m/s, 121.654 Hz** |

The damping of the two modes that make the flutter agrees to better than 0.00002 at every speed. So the answer does not hang on which spline card is used, nor on the exact list of k values.

## What went wrong

The journal keeps the errors too: the spline name without its number, the missing reference chord, a duplicate Mach-k set after a second click. And the results menu offered only constraint forces, which look like
[this](../MISTAKES.md#11-i-animated-forces-instead-of-motion) when animated.
