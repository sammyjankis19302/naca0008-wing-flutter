# Flutter of a nylon wing in Patran, Nastran and a neural network

**Theory of Aeroelasticity (AS374TFC), experiential learning (EL)** · RV College of Engineering, Bengaluru ·
7th semester, 2026–27 · guided by Dr. Promio Charles F

**Akula Uday Kiran · Ananya Hebbar · Jayathi R · Pratiksha Madiwalayya Gaddigimath · Sarvika Raju Chamarthy**

Knock a wing in slow air and it rings for a moment, then calms down. Blow the air fast enough and it
does the opposite: every cycle takes a little energy from the stream, and it bends and twists harder
until something breaks. That is flutter. At what airspeed does it happen to this wing, a solid nylon
NACA 0008 only 50 mm wide and 200 mm long? And how sure can we be of the answer?

I modelled the wing in **MSC Nastran** and **MSC Patran**, found how it vibrates (**SOL 103**), when it
flutters (**SOL 145**) and how it answers a kick and a shake in the air stream (**SOL 146**). I also
trained a **neural network** to predict the pressure on a wing section and sent its pressure back into
Nastran as a load (**SOL 101**). Every Nastran result below is read by a script from the output files in
this repository, and the ones that matter are checked again by an independent solver that uses no Nastran at all.

<p align="center"><img src="figures/flutter-mode.gif" width="92%" alt="The wing bending and twisting together in its flutter mode, with the tip section seen from the side"><br>
<sub>The flutter mode as Nastran computed it, slowed down about 200 times and drawn far larger than life.
Orange is above the rest position, blue below. The shape is the eigenvector at 100 m/s, just below the flutter
speed, where the SOL 145 deck asks for it.</sub></p>

---

## The short version

1. **The wing flutters at 102.0 m/s, at 121.7 Hz.** In still air its second bending mode sits at 112 Hz and
   its torsion mode at 170 Hz. The air pulls the two together until bending and twisting lock into one
   motion that grows.
2. **The number holds.** A finer aerodynamic panel moves it by 0.4 %, structural damping by 2.6 %, more
   modes by nothing. The same model built by hand in the Patran GUI gives the same speed to six digits.
3. **An independent solver, with no Nastran in it, says 101.8 m/s and 122.0 Hz.**
4. **The textbook estimate would have missed it.** With first bending and torsion only, strip theory says
   117 m/s. The dangerous partner here is the *second* bending mode.
5. **The first flutter is mild and passes; the second is violent.** The motion dies out again at 130.6 m/s,
   and a new flutter at 77 Hz takes over from 135.3 m/s.
6. **It never diverges, and Poisson's effect is the reason.** With rigid sections the lift would twist this wing off at
   159 m/s. The real one arches along the chord as it bends, and the arch turns the nose back down.
7. **A kicked wing rings the way the flutter solution says it should**, within 0.6 % in frequency and 0.11
   percentage points in damping, at four speeds.
8. **The network predicts the pressure on sections it has never seen to about 0.01 in Cp.** Its pressure bends
   the Nastran wing by 8.96 mm; an independent solution of the same load gives 8.95 mm.
9. **Four things we presented in December were wrong**, one of them a divergence speed that does not exist.
   They are corrected here and explained in [MISTAKES.md](MISTAKES.md). [Our report](report/README.md) is here as we
   wrote it, with the corrections listed beside it.

---

## The wing

![the wing, its mesh and its section](figures/wing-and-mesh.png)

| | |
|---|---|
| shape | NACA 0008, chord 50 mm, span 200 mm, 4 mm thick at most, no sweep, no taper |
| material | solid Nylon-6: E = 2.0 GPa, ν = 0.35, ρ = 1140 kg/m³; the wing weighs 31 g |
| support | clamped at the root, standing on a wall |
| air | sea level, 1.225 kg/m³, at zero incidence |
| mesh | 24 × 4 × 24 quadratic bricks (CHEXA with 20 nodes) |
| tools | Patran 2024.1 with FlightLoads, MSC Nastran 2024.1, Python |

A short [Python script](wingfe/mesh.py) writes the mesh; Nastran and Patran both read it.

The four Nastran solutions each answer one question. [Theory note 2](theory/02-what-nastran-solves.md)
shows the equation behind each of them and which cards feed it.

| solution | the question | decks |
|---|---|---|
| SOL 101, statics | how far does the wing bend under a given pressure? | [1 deck](nastran/sol101_static) |
| SOL 103, normal modes | how does it like to vibrate, with no air? | [3 meshes](nastran/sol103_modes) |
| SOL 145, flutter | at which airspeed does the motion stop dying out? | [7 decks](nastran/sol145_flutter) |
| SOL 146, response | what does it do when it is kicked or shaken in the air stream? | [6 decks](nastran/sol146_response) |

## How it likes to vibrate (SOL 103)

![the first six modes](figures/mode-shapes.png)

Three of these matter for flutter: first bending (18.1 Hz), second bending (112.1 Hz) and first torsion
(170.1 Hz). Chordwise bending moves the wing in its own plane, where a thin wing feels no lift, so the air
leaves it alone.

![mesh convergence](figures/mesh-convergence.png)

The medium mesh, used in every Nastran run that follows, is within 0.21 % of the fine one. The coarse mesh is
1.6 % low in torsion, and torsion is the mode flutter depends on most. A plain beam formula gives 17.8, 111.5
and 165 Hz, so the numbers are where they should be.

## The air around it

![the aerodynamic panel](figures/aero-panel.png)

SOL 145 needs no mesh in the air. The doublet-lattice method turns the wing into a flat sheet of 80 boxes, each
carrying a line of pressure doublets, and the air must follow the moving sheet at one point per box. A spline ties the sheet to 625 points on the wing's mid-plane. The wall at the root acts as a mirror.

The air's answer depends on the *reduced frequency* k = ωc / 2V: while the air crosses the chord, the motion
advances by 2k radians. The decks tabulate it from k = 0.001 to 5, which covers every mode at every speed.
It also depends on the Mach number, so I used four runs, each at the Mach number of the speeds it covers.

## When it flutters (SOL 145)

![damping and frequency against airspeed](figures/vg-vf.png)

The top plot decides everything. Below the line, a disturbance dies out. Above it, it grows.

| airspeed | what happens | frequency | Mach |
|---|---|---|---|
| **102.0 m/s** | **flutter begins** (second bending with torsion) | **121.7 Hz** | 0.300 |
| 117.5 m/s | it is at its strongest, g about 0.06, and takes three to four cycles to double | 116 Hz | 0.345 |
| 130.6 m/s | it dies out again | 112.6 Hz | 0.384 |
| 135.3 m/s | a second flutter begins (the torsion branch) | 76.7 Hz | 0.398 |
| 190–195 m/s | the second flutter stops oscillating and simply runs away | → 0 | 0.56 |

The first flutter is a *hump*: it rises above the line and sinks again. Humps deserve suspicion, because a
small change in the model can push the whole hump under the line. So I changed the model:

![the flutter speed under changes to the model](figures/flutter-checks.png)

(7 and 12 are the modes asked for. In both cases Nastran adds six "residual" shapes of its own.)

### Why the air feeds it

![what the flutter mode is made of](figures/flutter-mode.png)

The flutter mode is mostly second bending, with a third as much first bending and a quarter as much torsion.
Height and twist are out of step, and that is what lets the air do work. At the tip the twist comes 39° later than
the height, and there the air brakes the wing. The middle of the wing moves the other way, so there the same twist
runs *ahead* of the height, and the air feeds it. Added up box by box over one cycle:

![where the air puts energy in](figures/energy.png)

At 80 m/s the air takes energy out almost everywhere. By 102.5 m/s the front of the middle of the wing takes
energy *in*, the tip and the rear of the middle lose it, and the two sides all but cancel. At 115 m/s the gains win.
The maps come from the [independent solver](#checking-nastran-without-nastran), and each total matches the
damping g that Nastran plots above to 0.001.
[Theory note 1](theory/01-why-a-wing-flutters.md) goes through it step by step.

### Why it never diverges

![why this wing has no divergence speed](figures/why-no-divergence.png)

A straight wing has a second enemy, which needs no oscillation: divergence. The lift acts ahead of the axis the wing
twists about, so lift makes twist, twist makes lift, and at some airspeed the wing twists off. With rigid sections
this one would do so at 159 m/s.

The real wing has no such speed, at any Mach number tried up to 0.7. When it bends up, its sections arch along the chord, as
a bent eraser does (Poisson's effect). The arch makes lift of its own, at mid-chord. That is behind the axis, so it turns the nose down. In
Nastran's first bending mode the sections arch 0.349 times as much as the span bends, and nylon's Poisson's ratio is
0.35. Take the effect out of the material, and a divergence speed comes back.
[The whole argument](theory/01-why-a-wing-flutters.md#divergence-and-why-there-is-none-here).

## The same model by hand, in Patran

<p align="center"><img src="figures/patran/model-in-patran.jpg" width="88%" alt="The wing in Patran 2024.1 with the list of flutter roots"><br>
<sub>The wing in Patran 2024.1, with the flutter results attached. The list on the right holds the flutter roots at
100 m/s: 122.07 Hz is the one about to flutter.</sub></p>

The 80–125 m/s case was built twice: as a text deck, and by hand through the FlightLoads menus. By hand
means: import the mesh, draw the flat plate, spline it, set the Mach and k pairs, set up the flutter
subcase, run. Patran picked a different spline card and I typed a different list of k values.
The flutter speed came out at 102.025 m/s both ways. [patran/](patran) has the steps, the deck Patran wrote and an
excerpt of its journal, wrong turns included. The database itself is in the [release](https://github.com/sammyjankis19302/naca0008-wing-flutter/releases/tag/data-v1).

## A kick (SOL 146)

![the wing after a kick at four speeds](figures/kick.png)

Flutter solutions give eigenvalues, not motion. SOL 146 gives motion: a push at the trailing edge of the tip,
one millisecond long and 0.5 N at its peak, and then the wing is left alone. The faster the air, the sooner the bending dies. If the flutter solution
is right, the frequencies and damping hidden in these curves must be the ones it predicts.

![damping and frequency from both solutions](figures/damping-two-ways.png)

They are, for all three modes. At 80 m/s the torsion squares even sit between the two Mach numbers of the SOL 145
runs, where the true one is. Both solutions share the same modes and the same doublet lattice, so this
tests the flutter *method*, not the aerodynamics. The aerodynamics are tested further down.

## A shake (SOL 146)

![response to shaking at every frequency](figures/shake.png)

Here a force shakes the tip at every frequency from 0 to 500 Hz, at 80 m/s. Without air the model has no damping at
all, and the peaks are infinitely high (the plot stops where the 1 Hz grid happens to land). The air flattens
the 18 Hz peak into a bump and moves the torsion peak from 170 to 145 Hz: the pull towards flutter, already
visible 22 m/s below it.

![pressure on the panel while it is shaken](figures/pressure-maps.png)

## A neural network for the pressure

The brief also asked for a predictive model: give it a wing section and an airspeed, and get back the pressure,
steady and unsteady, ready to go into Nastran as a load. So the network takes a section, an incidence and a Mach
number and returns the pressure all the way round, in well under a millisecond.

![pressure on three sections the network never saw](figures/network-sections.png)

It learned from 3,000 random sections computed with a panel method, and was tested on 400 others. Two versions
are compared: a network that predicts all 120 pressures at once, and a reduced-order model that predicts only how much
of 19 typical pressure shapes is present.

| | trained weights | error in Cp (rms) | error in normal force (rms) |
|---|---|---|---|
| neural network | 49,272 | 0.0098 | 0.0031 |
| reduced-order model, 19 shapes | 21,043 | 0.0153 | 0.0088 |

![how large the errors are](figures/network-scores.png)

A second network does the same for a section that heaves and pitches, which is what flutter needs. On 60 motions
it had not seen, its lift is off by 0.5 % on average and 1.2 % at worst.

![unsteady pressure at the flutter condition](figures/network-unsteady.png)

The training data come from two solvers written for this project, a panel method and a vortex method, not from
CFD or a wind tunnel. The networks inherit their limits: no viscosity, no stall, two dimensions.
[Theory note 4](theory/04-learning-the-pressure.md) has the solvers, their checks and the pressure shapes.

### Back into Nastran (SOL 101)

![from the network to a bent wing](figures/static-load.png)

At 40 m/s and 2° the network's pressure goes on the skin as 1,152 PLOAD4 cards. The support reaction in Nastran is
2.324 N, against 2.309 N of lift from the panel method. The tip rises by 8.96 mm; the independent solver gives
8.95 mm. The same section pressure is used all along the span, so a real wing, which loses lift
towards its tip, would bend less.

## Checking Nastran without Nastran

Changing a Nastran model and running Nastran again cannot show that Nastran, or my use of it, is right.
So this repository also holds an independent solver, about 500 lines of Python: brick finite elements
([`wingfe/hexfe.py`](wingfe/hexfe.py)), the spline, a doublet lattice and the p-k method
([`flutterlab/`](flutterlab)). From the decks it takes the mesh, the material,
the clamp and the choice of spline points. The rest it works out again.

![Nastran and the independent solver](figures/independent-check.png)

| | Nastran | independent solver |
|---|---|---|
| second bending, torsion | 112.14 Hz, 170.09 Hz | 112.28 Hz, 170.77 Hz |
| **flutter begins** | **102.02 m/s, 121.65 Hz** | **101.83 m/s, 122.02 Hz** |
| stable again | 130.61 m/s, 112.58 Hz | 131.93 m/s, 112.48 Hz |
| second flutter begins | 135.33 m/s, 76.67 Hz | 135.83 m/s, 76.99 Hz |
| shaking, 0–500 Hz, on Nastran's modes | | tip height within 1.7 % of the peak, twist within 3.3 % |

It also shows how much the theory matters. Strip theory treats each slice of the wing as part of an endless one:

![strip theory against Nastran](figures/textbook-estimate.png)

With the two modes a textbook would pick, it sees only the second flutter, and too early. With all seven modes it sees the
hump rise towards the line at 102 m/s but not cross it. Finding this flutter takes both the second bending mode and
three-dimensional aerodynamics. [Theory note 3](theory/03-the-independent-solver.md).

## What this model leaves out

* **Everything here is linear.** It says when flutter starts, not how large it becomes.
* **The air has no viscosity and the panel no thickness.** At 102 m/s the chord Reynolds number is about 350,000. The
  boundary layer is thin at zero incidence, but it is not in the model.
* **The nylon is ideal.** Its stiffness changes with humidity, temperature and frequency, and flutter speed goes with the
  square root of stiffness: 10 % less stiffness, about 5 % less speed.
* **There is no experiment.** The checks show that the equations are solved correctly. Only a wind tunnel can show that they
  are the right equations for a real wing.

---

## Repository layout

```
nastran/       the decks by solution, the shared meshes, and Nastran's output files
patran/        the same flutter model built in the GUI: steps, Patran's own deck, its journal
wingfe/        the wing's geometry, the mesh writer, and the independent finite elements
flutterlab/    the independent aerodynamics: spline, doublet lattice, p-k method, strip theory
aeroml/        panel method, vortex method, neural networks, and the PLOAD4 writer
analysis/      one script per result; run_all.py rebuilds everything
results/       the numbers behind every figure and table (CSV), with an index
figures/       the figures, with an index
data/          mode shapes, training data, trained networks
theory/        four notes, from first principles
report/        our experiential learning report, and what to correct in it
tests/         88 checks
tools/         copies mode shapes out of Nastran's binary files
```

## Running it

```bash
pip install -r requirements.txt
python analysis/run_all.py          # every table and figure, about two minutes; no Nastran needed
python -m pytest tests              # 88 checks
python nastran/expand.py            # the decks as single files, ready for Nastran
```

Predict a pressure and write it as Nastran cards, or make a mesh of your own:

```bash
python -m aeroml.pressure_load 0008 --alpha 2 --speed 40 > pressure.bdf
python -m wingfe.mesh 24 4 24 my_wing.bdf
```

To run the decks in Nastran, see [nastran/README.md](nastran/README.md).

## Files too large for the repository

Nastran's binary results (`.op2`, for Patran, HyperView or pyNastran), the Patran database and the full 40 MB printout of its
run are in this repository's **[release](https://github.com/sammyjankis19302/naca0008-wing-flutter/releases/tag/data-v1)** (`data-v1`). Nothing in `analysis/` needs them. [data/README.md](data/README.md) lists them with checksums.

---

## Team

**Akula Uday Kiran**, **Ananya Hebbar**, **Jayathi R**, **Pratiksha Madiwalayya Gaddigimath** and **Sarvika Raju Chamarthy**,
Department of Aerospace Engineering, RV College of Engineering, Bengaluru. Guided by **Dr. Promio Charles F**, Associate
Professor.

We did the project together, and [our report](report/README.md) covers all of it. This repository holds Uday's part: the Patran
and Nastran work and the neural network. Thank you to Dr. Promio Charles F for guiding us through it.

## How this was made

The Python was written with the help of Claude, an AI assistant: the mesh writer, the solvers behind the training data, the
networks, and the independent solver. The independent solver, the energy maps, the corrections and the explanation of the missing
divergence were added after the presentation, while putting this repository together. None of it is taken on trust: the tests check it against textbook answers and against Nastran.

| when | what |
|---|---|
| 9 December 2026 | mesh study, the seven flutter decks, the same model in Patran, the first networks and the pressure load |
| 10 December | the four kicks |
| 17 December | shaking from 0 to 500 Hz, with and without air |
| 18 December | presented |
| 20 December | the report |
| 25 December | this repository: every number re-derived, the independent solver, the corrections, the reason there is no divergence |

What went wrong on the way is in [MISTAKES.md](MISTAKES.md). The papers and books behind it all are in [RESOURCES.md](RESOURCES.md).

## License

MIT for the code. The Nastran decks, results, figures and notes are free to use too; a mention is appreciated. The report is the
work of all five of us.
