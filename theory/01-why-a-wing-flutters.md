# 1. Why a wing flutters

Code: [`analysis/flutter_mode.py`](../analysis/flutter_mode.py), [`analysis/flutter.py`](../analysis/flutter.py),
[`analysis/divergence.py`](../analysis/divergence.py). Results: [`results/flutter_mode.csv`](../results/flutter_mode.csv),
[`results/flutter_points.csv`](../results/flutter_points.csv), [`results/divergence.csv`](../results/divergence.csv).

## Resonance is not flutter

Push a swing in time with its motion and it goes higher. That is resonance: something outside pushes, at the right
rhythm. In flutter nobody pushes. The air flows past at a steady speed. The wing's own motion disturbs the flow,
the disturbed flow pushes back on the wing, and if that push happens to come at the right moment of the cycle, the wing feeds
itself.

So the question is not how strong the air is, but *when* it pushes.

## One motion alone is safe

Let the wing only bend. When a slice of it moves up at speed w, it meets the air slightly from above, at an angle
w / V. Its lift drops. Moving up, it is pushed down; moving down, it is pushed up. The air always works against the motion. Bending on its
own is damped, and more so the faster the air: 9 % of critical at 30 m/s, 32 % at 80 m/s for this wing's first
bending mode.

![a kick at four speeds](../figures/kick.png)

## Two motions together are not

Now let it bend *and* twist at the same frequency. The twist makes a lift of its own, in step with the twist. Whether
that lift helps or brakes the bending depends only on the delay between the two motions.

Take one slice with height h and twist a (nose up):

```
h = H cos(wt)               its velocity is   -w H sin(wt)
a = A cos(wt + phi)         lift from twist    L = c A cos(wt + phi),   c > 0
```

The work this lift does on the slice in one cycle is

```
W = integral of L dh = pi c A H sin(phi)
```

* phi = 0: twist and height in step. Half the cycle the lift helps, half it brakes. No net work.
* 0 < phi < 180 degrees: the twist runs ahead of the height. The lift points up while the slice moves up. The air **feeds** the motion.
* phi < 0: the twist runs behind. The air **brakes** it.

## What happens on this wing

At 100 m/s, just below the flutter speed, the tip twist runs 39 degrees *behind* the tip height, so the tip is braked. But in second
bending the middle of the wing moves almost opposite to the tip: when the tip is up, the middle is down, and it moves half as far again. Seen from
the middle, the twist runs 158 degrees *ahead* ([`results/flutter_phase.csv`](../results/flutter_phase.csv)), and sin(158) is positive. The middle is fed.

![the energy each part of the wing gains or loses](../figures/energy.png)

This map comes from the full aerodynamics, not from the one-line formula above. It adds up, for every box of the aerodynamic
panel, the pressure times the velocity over one cycle. Fed boxes are orange, braked ones blue. The three totals are -0.072, +0.005 and
+0.064, and they equal the damping g that the flutter solution gives at those speeds. That is no accident:

```
g = (work done by the air in one cycle) / (pi w^2 u*u)          u: modal amplitudes, unit modal mass
```

Flutter begins where the feeding exactly pays for the braking.

## Why the frequencies must meet first

Two motions can only keep a fixed delay if they have the same frequency. In still air second bending (112 Hz) and torsion
(170 Hz) do not. The air changes that. Twist the nose up and the lift, which acts near the quarter chord, ahead of the
axis the wing twists about, turns the nose up further. The air works like a spring with the wrong sign, and torsion gets softer as the speed rises: 168 Hz at
20 m/s, 157 at 60, 145 at 80. Near 98 m/s it meets second bending, which has risen from 112 to 122 Hz.

![damping and frequency against airspeed](../figures/vg-vf.png)

From there the two modes stop being two. One combination of them is fed and rises towards the line, the other is braked and sinks. This is
*coalescence* flutter, the classic kind. The two are nearly enough on their own: given nothing but second bending and torsion, the doublet lattice finds
the flutter at 103.0 m/s. First bending lowers that by 1.5 m/s ([`results/check_flutter.csv`](../results/check_flutter.csv)).

## A hump, and then the real thing

As the speed rises further, the torsion branch keeps falling: 112 Hz at 110 m/s, 84 at 130. The partners drift apart again, the
delay changes, and the first flutter dies out at 130.6 m/s. A flutter that comes and goes like this is called a hump mode. It is
often mild, and small changes in the model can hide or reveal it, which is why the
[checks](../README.md#when-it-flutters-sol-145) matter.

The torsion branch goes on falling towards first bending. That coupling is the one in textbooks, and it is violent: 5 m/s past its onset at 135.3 m/s the motion
nearly doubles with every cycle.

## Divergence, and why there is none here

A wing can also fail without any oscillation: the lift twists it, the twist makes more lift, and beyond some speed the wing's stiffness cannot
hold it. In the equations that is a solution that stands still, and a speed at which

```
K u = q Q(0) u          K: stiffness,  Q(0): steady aerodynamics,  q: dynamic pressure
```

has an answer with a real, positive q.

A straight wing is expected to have such a speed. The lift acts at the quarter chord, and this wing twists about an axis at 0.36 of the chord, so
lift always turns the nose up. For a uniform wing with rigid sections the answer fits on one line:

```
q = pi^2 GJ / (4 L^2 c e a)          e: from the quarter chord to the axis,   a = 2 pi: lift slope
```

It gives 144 m/s. Strip theory gives 141, and the doublet lattice, which knows that lift fades towards the tip, 159.

And yet the real wing has none. With its true mode shapes no q comes out real, at any Mach number from 0 to 0.7.

The catch is the word *rigid*. Bend an eraser and it also arches the other way, across its width: the side that is stretched along the span
shrinks along the chord. That is Poisson's effect, and the wing does the same. In Nastran's first bending mode the sections at mid-span arch 0.349 times as
much as the span bends ([`results/arching.csv`](../results/arching.csv)). Nylon's Poisson's ratio is 0.35.

![why this wing has no divergence speed](../figures/why-no-divergence.png)

An arched section makes lift without any incidence, and that lift acts at mid-chord, *behind* the axis. So the lift bends the wing up, the sections arch, and
the arch turns the nose back down. Here that is enough to remove the danger completely. To be sure that this is the reason,
[`analysis/divergence.py`](../analysis/divergence.py) takes the arching away in two ways:

| | divergence speed |
|---|---|
| the wing as it is | none |
| the same mode shapes, with every section kept straight | 159 m/s |
| a nylon with Poisson's ratio 0, but the same E and shear stiffness (coarse mesh) | 163 m/s |
| the same with Poisson's ratio 0.2 | 184 m/s |
| the same with Poisson's ratio 0.25 or more | none |

The exact limit moves a little with the mesh: 0.24 on the coarse one, between 0.20 and 0.23 on the medium one. Nylon, aluminium and steel are all above it.

This is not a rule for all wings. A flat plate twists about mid-chord, exactly where the arch lifts, so there the arch has no lever arm; NACA's divergence tests on
flat plates showed no obvious effect of it. Ribs stop a hollow wing from arching. And in a composite wing the effect can be made stronger on purpose. The
sources are in [RESOURCES.md](../RESOURCES.md#divergence).

It is also academic here, because flutter comes first, at 102 m/s. But we presented a divergence speed of 190.3 m/s, and that number was a misreading:
[MISTAKES.md](../MISTAKES.md#1-we-reported-a-divergence-speed-that-does-not-exist).
