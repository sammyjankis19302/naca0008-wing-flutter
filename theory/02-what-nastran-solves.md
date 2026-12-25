# 2. What Nastran solves

Decks: [`nastran/`](../nastran). Reader for the output: [`analysis/f06.py`](../analysis/f06.py).

"SOL" stands for solution sequence. The number tells Nastran which problem to solve; the rest of the deck describes the wing, the air and the
loads. All four problems here use the same wing: K is its stiffness matrix, M its mass matrix, u how far every point moves.

## SOL 101: bend it

```
K u = F
```

Loads in, deflection out. Here F is the pressure predicted by the neural network, one PLOAD4 card for each of the 1,152 brick faces on
the skin. On a solid element a positive PLOAD4 pressure pushes *into* the brick.

*Check it by* adding up the support reactions: they must cancel the load. Here -2.3242 N against +2.3242 N.

## SOL 103: let it ring

```
K u = w^2 M u
```

No load at all. The solutions are the shapes in which the wing can vibrate by itself, and w their frequencies (in radians per second; divide by 2 pi for Hz).
EIGRL asks for them. Everything after this is done with a handful of these shapes instead of all 33,840 unknowns: the motion of the wing is written as a sum of modes,
each with its own amplitude.

*Check it by* refining the mesh, and with a beam formula: first bending 17.8 Hz by hand, 18.1 Hz here.

## SOL 145: put it in the wind

For a wing in an air stream of speed V and dynamic pressure q, moving as u exp(pt):

```
[ p^2 M + K - q Q(k, Mach) ] u = 0
```

Q is what the air does in return for the wing's motion. The doublet-lattice method computes it from the panel (CAERO1), the
spline (SPLINE1) and a table of Mach numbers and reduced frequencies (MKAERO1). It is complex: part of the force follows the wing's velocity rather than its position, and the wake delays all of it.

There is a catch. Q is only known for steady oscillation, at a reduced frequency k = w c / 2V, but a growing or dying motion is not steady. The **p-k method** uses
the Q of steady oscillation anyway, at the frequency of the motion, and repeats until p and k agree. This is an approximation everywhere except at the flutter point itself, where the motion *is* steady. That is
exactly where it matters.

The FLUTTER card names three lists (FLFACT): density ratios, Mach numbers, speeds. A negative speed asks for the flutter shape at that speed.

### Matched Mach numbers

One run uses one Mach number, but every speed has its own. A flutter speed only counts if the two fit: 102.0 m/s is Mach 0.300 at sea level, and the run that found it used
0.30. The other speeds come from runs at 0.15, 0.40 and 0.55.

### Reading the flutter table

Search the `.f06` for `FLUTTER  SUMMARY` (two spaces). Each root has one table:

| column | meaning |
|---|---|
| KFREQ | reduced frequency k |
| VELOCITY | airspeed |
| DAMPING | g = 2 Re(p) / Im(p). **Positive grows.** |
| FREQUENCY | Im(p) / 2 pi, in Hz: how often it really swings, damping included |
| COMPLEX EIGENVALUE | p itself, in 1/s |

Flutter is where g changes from minus to plus. Two traps, and we stepped into both:

* **g is not the damping ratio.** The damping ratio is zeta = -Re(p) / |p|. For light damping zeta = -g/2 nearly; at 80 m/s first bending has
  -g/2 = 32.7 % but zeta = 31.1 %.
* **A root that does not oscillate** has frequency zero, and its DAMPING column means something else. And the numbers of the roots are only labels: between two speeds, "root 1" can become a different root. Always
  check with the eigenvalue that you are still following the same one.

## SOL 146: kick it, shake it

```
[ -w^2 M + K - q Q(k, Mach) ] u = F(w)
```

The same equation with a load on the right. At a single frequency this is a shaking test (RLOAD1, FREQ1). For a kick, Nastran splits the push into frequencies, solves each one and adds the results back
together in time (TLOAD1, TSTEP).

Three numbers connect the wing to the air: `PARAM,MACH`, `PARAM,Q`, and the speed on the AERO card, which turns a frequency into k. **Leave out `PARAM,Q` and Nastran runs without complaint, but the air never pushes on the wing.** Deck
[FR80_noaero](../nastran/sol146_response/FR80_noaero.bdf) does this on purpose. How to notice it when it is not on purpose: the response has no imaginary part, and the peaks stand
at the still-air frequencies.

![with and without air](../figures/shake.png)

*Check it by* reading the frequency and damping out of the motion and comparing them with SOL 145.

### Reading a mode out of a motion

After the kick the wing moves in several modes at once. A sum of decaying oscillations, sampled at equal steps, has a useful property: the next samples are a fixed matrix times the present ones. The
eigensystem realisation algorithm (Juang and Pappa, 1985) finds that matrix from tables of the measured signal, and its eigenvalues are exp(p dt), one for every mode.
[`ring_modes`](../analysis/kick.py) does it in about twenty lines. On a made-up signal with three known modes it returns them to better than 0.1 %.

![damping and frequency from both solutions](../figures/damping-two-ways.png)
