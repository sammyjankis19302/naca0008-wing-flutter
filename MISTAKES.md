# What went wrong, and what I'd do differently

The first four matter most: they were in what we presented on 18 December or in [our report](report/README.md), and they only came to
light when every number was re-derived for this repository. Each one can be checked with a script here.

## In what we presented

### 1. We reported a divergence speed that does not exist

The report said the wing diverges at 190.3 m/s. The flutter table seems to show it: root 1 has frequency zero, and its damping changes from
minus at 190 m/s to plus at 195. Our script drew a line between the two and read off 190.3.

But it is not the same root. At 190 m/s root 1 is a harmless one, dying out at 27.8 per second, and it has hardly changed in 30 m/s. At 195 m/s the label "root 1" sits on something growing at 403.7 per second. That is one half of
the 77 Hz flutter, which has been unstable since 135 m/s and at that moment stops oscillating and splits in two.

![the roots near 190 m/s](figures/not-a-divergence.png)

A real divergence brings *one* root through zero. Here two appear at once, far above it. The independent solver settles it: solved directly, the static problem has no divergence speed at all, at any
Mach number tried from 0 to 0.7.

A straight wing normally does have one, so its absence needs a reason. There is one: when this wing bends, its sections arch, and the lift of the arch
turns the nose down. [Theory note 1](theory/01-why-a-wing-flutters.md#divergence-and-why-there-is-none-here) shows it.

**Now:** follow a root by its eigenvalue, not by its number. Never interpolate across a jump. And check a divergence speed with the static problem, where it either has a real answer or does not exist.

### 2. We compared two different kinds of frequency

SOL 145 prints the frequency at which the wing really swings, damping included. Our script for the kicked wing turned its measured frequency into the *undamped* one before comparing. At light damping nobody would notice.
First bending at 80 m/s has 32 % damping, and the two differ by 5 %.

It was off in damping as well. The report used zeta = -g/2, which is a small-damping shortcut: it says 32.7 % where the eigenvalue says 31.1 %.

| first bending at 80 m/s | kick (SOL 146) | flutter solution (SOL 145) | difference |
|---|---|---|---|
| as presented | 18.36 Hz | 17.57 Hz | +4.5 % |
| the same kind of frequency on both sides | 17.66 Hz | 17.56 Hz | +0.6 % |

The report explained the 4.5 % away: with so much damping, it said, frequencies are uncertain. They are not. The two solutions agree, and we had hidden it.

**Now:** write the definition next to the number, for both numbers, before comparing them. And treat a good excuse for a disagreement as a warning.

### 3. We quoted a ratio of two peaks when one of them is infinite

"The air lowers the bending peak 76 times." The wing without air has no damping in the model, so its peak has no height. The number we divided by was wherever a 1 Hz grid happened to land next to the resonance. On a finer
grid it would have been hundreds, or thousands.

**Now:** the plot shows the still-air curve for its frequencies only, and the text gives no ratio. The sign was in the output all along: without air, the response has no imaginary part.

### 4. We took the centre of gravity for the elastic axis

To explain the flutter, the report says that the lift acts 0.17 chords ahead of the elastic axis, which it puts at 0.42 of the chord. But 0.42 is the centroid of the section, the point where it would balance.

The axis the wing twists about is somewhere else. It is where a force bends the wing without twisting it, and in a thin solid section that is the centre of the *cubed* thickness, because bending stiffness goes with the cube. For a NACA 0008 that is 0.36 of the chord.
Pushing on the tip of the finite-element wing gives the same place.

No Nastran result changes, since no card asks for an elastic axis. But the lift's lever arm is 0.11 chords, a third shorter than we said, and the axis is what decides [whether a wing can diverge](theory/01-why-a-wing-flutters.md#divergence-and-why-there-is-none-here).

**Now:** find the axis by pushing on the model. [`divergence.py`](analysis/divergence.py) works it out from the section, and a test checks it on the finite elements.

## On the way there

### 5. The textbook estimate points at the wrong flutter

The project's quick estimate follows the classic recipe: first bending, first torsion, strip theory. It said 119 m/s at 77 Hz (the version in this repository says 117 at 76). Nastran says 102 m/s at 122 Hz.

The estimate is not nonsense. It finds the *second* flutter, the one Nastran puts at 135 m/s and 77 Hz. It cannot see the first, because second bending was never given to it. As a safety margin it is wrong in the dangerous direction.

![strip theory against Nastran](figures/textbook-estimate.png)

**Now:** put in every mode that could matter. An estimate says nothing about what was left out of it.

### 6. A coarse mesh is wrong where it hurts

The first runs used 576 bricks. In bending that mesh is within 0.4 %, which looks good enough. In torsion it is 1.6 % low, and this flutter waits for torsion to come down and meet bending. The flutter speed came out at 99.8 m/s, 2 % low. (That
run's output was not kept, so it is not in the results.)

**Now:** check the mesh on the mode the answer depends on, not on the first one in the list.

### 7. The table of reduced frequencies stopped too early

The first deck listed k only up to 1. At 20 m/s the torsion mode needs 1.3, and the second torsion mode needs 4. Outside its table Nastran has to extrapolate.

**Now:** work out k = w c / 2V for the highest mode at the lowest speed first. The decks here go to 5.

![the k values needed](figures/aero-panel.png)

### 8. The first way of measuring damping was wrong by a factor of eight

To read the damping of one mode, the first script filtered the others out and fitted a line to the envelope of what was left. On a test signal made with 8.81 % damping it reported 1.08 %. Counting the decay from peak to peak replaced it, and gave
8.84 %. That is what we presented. But it still needs one filter per mode, and second bending never made it through.

**Now:** no filter. [`ring_modes`](analysis/kick.py) finds all modes at once from the unfiltered motion, second bending included. It is tested on signals with known answers.

### 9. One sample too many

The vortex method averages over the last cycle of a motion. It took both ends of the cycle, 81 samples instead of 80, and counted one instant twice. The error was at most 1.2 %. It went into the training data, and from there
into the network.

**Now:** exactly one cycle, the data made again, and the unsteady network trained again. The steady network, whose pressures went to Nastran, was not affected and is unchanged.

### 10. The first unsteady network tried to learn what was already known

Its worst error on new motions was 23 %. It was busy learning that pressures grow with frequency and that pitching about one axis is related to pitching about another. The second is known exactly, the first nearly so.

**Now:** the physics is built in and only the rest is learned. The worst error is 1.2 %. [Theory note 4](theory/04-learning-the-pressure.md).

## In Patran

### 11. I animated forces instead of motion

For my Patran run the results menu offered only "Constraint Forces", so that is what I animated. Patran draws whatever it is given as a deflection, and this came out:

<p align="center"><img src="figures/patran/constraint-forces.jpg" width="70%" alt="Spikes growing out of the wing root in Patran"><br>
<sub>Not a deformed wing: the forces at the clamp, drawn as if they were movements.</sub></p>

The motion was in the result file of the text deck, `f2_flutter_m030.op2`, under "Eigenvectors".

**Now:** read the name of a result before looking at its picture. A wing that deforms only where it is clamped is not deforming.

### 12. Four small things that stop you in FlightLoads

* The FlightLoads button stays grey until *Analysis Type* is set to **Aeroelasticity**.
* A spline's name must end in a number, like `wingspl_2001`. The number becomes its ID on the card.
* The Mach and k pairs are refused until *Global Data* has a reference chord and span.
* Pressing *Apply* twice brings up errors about names that already exist. The first click had worked.

The last three are in [Patran's own journal](patran/journal_excerpt.txt).

## Small, but worth knowing

* **`PARAM,Q` in SOL 146.** Without it the air never pushes on the wing, and Nastran does not mention it.
* **Nastran on Windows writes its files in lower case.** `F2_flutter_M030.bdf` comes back as `f2_flutter_m030.f06`. A script that looks for the first spelling finds nothing, and ours made no plot.
* **Fixed-format lines may be 80 characters long at most.** Longer ones are rejected.
* **The edges are not sharp.** A NACA 0008 ends in a point, and a brick with no thickness cannot be solved, so both edges are 0.2 mm thick in the mesh. It is drawn in the [first figure](figures/wing-and-mesh.png).
