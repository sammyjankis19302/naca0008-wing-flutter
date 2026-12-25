# 4. Learning the pressure

Code: [`aeroml/`](../aeroml). Scores: [`results/network.csv`](../results/network.csv).

A flow solver takes a section and works out the pressure. A trained network has seen thousands of answers and returns a new one by a few matrix products, about 0.03 ms each. It knows nothing about air. It can only be as good
as the examples, so those come first.

## Where the examples come from

**Steady: a panel method** ([`panel.py`](../aeroml/panel.py), after Hess and Smith, 1967). The outline of the section is cut into 160 straight panels, each blowing or sucking a little air so that no flow passes through the
surface. One vortex strength, shared by all, is set by the condition that the air leaves the trailing edge smoothly (Kutta). The Prandtl-Glauert rule adds compressibility. It gives a NACA 0012 a lift slope of 6.90 per radian; thin-section theory with a thickness correction gives 6.86.

**Unsteady: a vortex method** ([`vortex.py`](../aeroml/vortex.py), after Katz and Plotkin). The chord is a row of 40 vortices. Each time the lift changes, a vortex leaves the trailing edge and drifts away, and its memory slows down the lift. Marched through a few cycles, it gives the pressure in step with the motion and a quarter cycle ahead of it.

![the two solvers against theory](../figures/solver-checks.png)

At the reduced frequency of the wing's flutter, 0.187, the vortex method is within 1.5 % of Theodorsen's exact lift. At k = 1.5 it is 5 to 6 % off. The network inherits this error: it cannot be better than its teacher.

## The steady network

| | |
|---|---|
| in | camber, its position, thickness, incidence, Mach number |
| out | Cp at 60 stations on the upper side and 60 on the lower |
| network | three hidden layers of 128, tanh |
| training | 3,000 random sections: camber 0-6 %, thickness 6-18 %, incidence -4 to 8 degrees, Mach 0-0.5; a quarter of them symmetric |
| test | 400 other random sections, never used in training |

![three unseen sections](../figures/network-sections.png)

## The reduced-order model

120 pressures are not 120 independent numbers. Proper orthogonal decomposition finds the few shapes that they are made of: the first is mostly the effect of incidence, the next bring in thickness and camber. With 19 of them,
99.999 % of the variation is kept.

![the pressure shapes](../figures/pressure-shapes.png)

The second model stores those 19 shapes, and its network predicts only how much of each is present. It needs less than half the weights. Its error, 0.015, is larger than the full network's 0.010, and ten times what the 19 shapes themselves could reach. So what limits it is the network
that predicts the amplitudes, not the number of shapes.

## The unsteady network, and why physics helps

The first version took the frequency and the pitch axis as inputs and learned everything from examples. On motions it had not seen, its worst error was 23 %. Two facts brought that down to 1.2 %:

* **Pitching about any axis is pitching about the quarter chord plus heaving.** For small motions this is exact. So the network learns two motions, and any axis follows by addition.
* **The pressures are known to grow with k,** roughly as 1 + k in pitch and k(1 + k) in heave. That growth is divided out before training, so the network sees numbers of similar size at every frequency.

![unsteady pressure](../figures/network-unsteady.png)

Whatever is known exactly should not be learned.

## From the network to Nastran

[`pressure_load.py`](../aeroml/pressure_load.py) multiplies Cp by the dynamic pressure and writes one PLOAD4 card for every brick face on the skin. A test checks that the network stored in this repository still produces exactly the 1,152 cards
that Nastran ran.

## Its limits

* Two-dimensional: the same pressure at every span station.
* No viscosity: no boundary layer, no stall, no drag.
* Only inside the ranges it was trained on. Outside them a network does not warn, it just guesses.

To do better, replace the teacher. [`train.py`](../aeroml/train.py) reads its examples from [`data/training/`](../data/training), and any table of sections and pressures at the same
stations will do, from CFD or from a wind tunnel.
