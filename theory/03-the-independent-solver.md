# 3. The independent solver

Code: [`wingfe/hexfe.py`](../wingfe/hexfe.py), [`flutterlab/`](../flutterlab). Results:
[`results/check_flutter.csv`](../results/check_flutter.csv), [`results/check_modes.csv`](../results/check_modes.csv),
[`results/divergence.csv`](../results/divergence.csv).

A second program that agrees with the first is worth more than any number of repeat runs, provided the two share as little as possible. This one shares the
wing: the nodes, the bricks, the material, the clamp and the choice of 625 spline points are read from the Nastran decks. Everything else is computed again.

## Step 1: the wing

A brick with 20 nodes: 8 corners and 12 mid-edges. Inside it, the motion is a blend of the motions of its nodes, using the *serendipity* shape functions. Stretching follows from
the slopes of the blend, stress from stretching, and stiffness from the energy of both, added up at 3 x 3 x 3 points inside the brick. Adding all bricks gives K and M, and the modes follow.

| mode | Nastran | independent | |
|---|---|---|---|
| first bending | 18.06 Hz | 18.07 Hz | +0.1 % |
| second bending | 112.14 Hz | 112.28 Hz | +0.1 % |
| first torsion | 170.09 Hz | 170.77 Hz | +0.4 % |

Small differences are expected. Nastran places the mass at the nodes, this program spreads it through the brick, and the two integrate the stiffness differently.

*Tests:* moving and turning the wing as a rigid body creates no force; uniform stretching is reproduced exactly (the patch test); the mass is right.

## Step 2: from the wing to the panel

The panel's boxes do not sit on the wing's nodes. An infinite-plate spline (Harder and Desmarais, 1972) bridges them: imagine a thin endless plate pinned to 625 points of the wing. Its bent shape gives the height
and the slope at every box. Read backwards, the same rule sends the load of every box to the wing without gaining or losing force.

*Tests:* a flat tilted plane comes back exactly; the plate passes through its pins.

## Step 3: the air

The doublet-lattice method (Albano and Rodden, 1969). Each box carries a line of pressure doublets along its 1/4-chord. The air must flow along the moving surface at the 3/4-chord point:

```
w = D dCp                 w = dh/dx + i w h / V       (normalwash over airspeed)
```

D(r, s) says how much the pressure on box s blows through box r. It comes from the kernel function of small disturbances in a subsonic stream. The steady part is integrated exactly; the unsteady rest is fitted with a parabola along the
doublet line. The wall is a mirror: every box has a twin on the other side.

On a regular panel, two boxes only see each other's relative position, so the 6,400 entries of D need just 435 integrals.

*Tests:* the kernel integral against direct numerical integration; a half wing with the mirror against the whole wing without it; a very long wing against 2 pi (steady) and Theodorsen (unsteady).

## Step 4: flutter

The [p-k method](02-what-nastran-solves.md#sol-145-put-it-in-the-wind), with seven modes. Here the Mach number can be matched at *every* speed, not only near the four values run in Nastran.

![Nastran and the independent solver](../figures/independent-check.png)

Flutter begins at 101.8 m/s against Nastran's 102.0. With Nastran's modes in place of its own it gives 101.5, so of the difference about 0.5 m/s is aerodynamics and 0.3 m/s structure,
with opposite signs. A finer panel (20 x 12) moves it to 102.3, just as it moves Nastran from 102.0 to 102.4.

On Nastran's modes, the same solver also gives the [response to shaking](../README.md#a-shake-sol-146) at 501 frequencies. The height of the tip stays within 1.7 % of Nastran's peak, and its twist within 3.3 %. The dips between the resonances above 200 Hz differ more: there the response is the sum of many small
contributions, and Nastran adds extra "residual" shapes for the modes that were left out, which this program does not.

## What strip theory misses

Before the doublet lattice there was strip theory: cut the wing into slices and give each the lift of an endless wing (Theodorsen, 1935). [`flutterlab/strip.py`](../flutterlab/strip.py) puts it into the same p-k solution.

![strip theory against Nastran](../figures/textbook-estimate.png)

| method | first flutter it finds |
|---|---|
| strip theory, first bending and torsion | 117.4 m/s, 75.9 Hz |
| strip theory, seven modes | 120.0 m/s, 78.6 Hz |
| doublet lattice, seven modes | 101.8 m/s, 122.0 Hz |

Strip theory gives the tip as much lift as the rest; on the real wing the pressure leaks round the tip and the lift fades. That difference hides the hump: the seven-mode strip calculation comes
within g = -0.02 of flutter near 102 m/s and then turns away. An estimate like that would clear this wing to fly 15 to 18 m/s too fast.

Strip theory also keeps every section straight, and the real ones [arch](01-why-a-wing-flutters.md#divergence-and-why-there-is-none-here). That is not why it misses. With straight sections the doublet lattice still finds the first
flutter, and it lasts from 99 to 141 m/s instead of 102 to 132. The arching holds it back a little.
