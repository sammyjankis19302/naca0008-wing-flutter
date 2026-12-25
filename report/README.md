# Our report

[`NACA0008_Aeroelasticity_EL_Report.pdf`](NACA0008_Aeroelasticity_EL_Report.pdf) is the 28-page experiential learning report for *Theory of Aeroelasticity* (AS374TFC), dated 20 December 2026, by Akula Uday Kiran,
Ananya Hebbar, Jayathi R, Pratiksha Madiwalayya Gaddigimath and Sarvika Raju Chamarthy, guided by Dr. Promio Charles F. It is kept here unchanged.

## What to correct in it

The main results stand: flutter at 102.0 m/s and 121.7 Hz, the natural frequencies, and the deflections from Nastran. But rebuilding the Nastran and neural-network parts from the raw files showed that some statements need
correcting. Where the report and this repository differ, the repository is right.

| where | the report says | now |
|---|---|---|
| Abstract; sections 5.4, 6.2 and 7; Table 7 | the wing diverges at 190.3 m/s | it has no divergence speed. The number came from reading two different roots as one ([mistake 1](../MISTAKES.md#1-we-reported-a-divergence-speed-that-does-not-exist)) |
| Section 6.4, Table 8 | the first-bending frequencies of SOL 146 and SOL 145 differ by up to 4.5 %, because the motion dies out too fast to measure | one was the undamped frequency and the other the damped one. Like for like they differ by 0.6 % at most, and the damping ratios by 0.11 points instead of 0.5 ([mistake 2](../MISTAKES.md#2-we-compared-two-different-kinds-of-frequency)) |
| Section 6.5, Eq. (6.2) | the first peak is expected at 15.6 Hz | the same mix-up. With the undamped 18.5 Hz and a damping ratio of 32 % it is 16.5 Hz; the peak is at 16 |
| Sections 3.6 and 6.2 | the elastic axis is at 0.42 of the chord, and the lift acts 0.17 chords ahead of it | 0.42 is the centroid. The wing twists about 0.36 of the chord, so the lift acts 0.11 chords ahead ([mistake 4](../MISTAKES.md#4-we-took-the-centre-of-gravity-for-the-elastic-axis)) |
| Section 6.2 | first bending is not involved in the flutter | nearly. Second bending and torsion alone flutter at 103.0 m/s; first bending brings that down to 101.5 (independent solver). In the flutter shape it is a third as large as second bending |
| Sections 6.9 and 6.10, Tables 11 and 12 | vortex method within 1.7 % and 5.5 % of theory; unsteady network 0.51 % on average, 1.27 % at worst; reduced-order model 1.64 % and 11.0 % | 1.6 % and 6.1 %; 0.51 % and 1.22 %; 1.63 % and 10.6 %. One sample too many had slipped into the training data ([mistake 9](../MISTAKES.md#9-one-sample-too-many)) |

## Where to find each part

| in the report | in this repository |
|---|---|
| 5.2 and 6.1, structure and natural modes | [`nastran/sol103_modes/`](../nastran/sol103_modes), [`results/modes.csv`](../results/modes.csv) |
| 5.3, aerodynamic panel and spline | [the air around it](../README.md#the-air-around-it) |
| 5.4, 6.2 and 6.3, flutter | [`nastran/sol145_flutter/`](../nastran/sol145_flutter), [`patran/`](../patran), [theory note 1](../theory/01-why-a-wing-flutters.md) |
| 5.5 and 6.4, response to a kick | [`nastran/sol146_response/`](../nastran/sol146_response), decks `R30` to `R80` |
| 5.6 and 6.5, response to shaking ("Model B") | the same folder, decks `FR80` |
| 5.8, 6.9 and 6.10, neural networks | [`aeroml/`](../aeroml), [theory note 4](../theory/04-learning-the-pressure.md) |
| 5.9 and 6.11, the network's pressure as a load | [`nastran/sol101_static/`](../nastran/sol101_static) |
| 6.12, the network's loads in strip theory | not repeated here. [Theory note 3](../theory/03-the-independent-solver.md) shows what strip theory misses, with the exact two-dimensional lift |
| 5.7 and 6.6 to 6.8, the fluid–structure simulation and the Nastran run made for it ("Model A") | in the report only |
