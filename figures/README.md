# Figures

Every figure is made by a script in [`analysis/`](../analysis), except the two pictures from Patran.

| figure | shows | made by |
|---|---|---|
| [flutter-mode.gif](flutter-mode.gif) | the wing in its flutter mode, moving | `flutter_mode.py` |
| [wing-and-mesh.png](wing-and-mesh.png) | the wing, its section and its blunted trailing edge | `wing_model.py` |
| [aero-panel.png](aero-panel.png) | the 80 boxes, the spline points, the reduced frequencies needed | `wing_model.py` |
| [mode-shapes.png](mode-shapes.png) | the first six natural modes | `modes.py` |
| [mesh-convergence.png](mesh-convergence.png) | three meshes and the independent finite elements | `modes.py` |
| [vg-vf.png](vg-vf.png) | damping and frequency against airspeed: where it flutters | `flutter.py` |
| [flutter-checks.png](flutter-checks.png) | the flutter speed under changes to the model | `flutter.py` |
| [not-a-divergence.png](not-a-divergence.png) | what really happens at 190 m/s | `flutter.py` |
| [flutter-mode.png](flutter-mode.png) | what the flutter mode is made of, and its timing | `flutter_mode.py` |
| [why-no-divergence.png](why-no-divergence.png) | what keeps this wing from diverging | `divergence.py` |
| [energy.png](energy.png) | where the air feeds the wing and where it brakes it | `flutter_mode.py` |
| [kick.png](kick.png) | the wing after a push, at four speeds | `kick.py` |
| [damping-two-ways.png](damping-two-ways.png) | SOL 146 against SOL 145 | `kick.py` |
| [shake.png](shake.png) | the response from 0 to 500 Hz, with and without air | `shake.py` |
| [pressure-maps.png](pressure-maps.png) | the pressure on the panel while it is shaken | `shake.py` |
| [independent-check.png](independent-check.png) | Nastran against the independent solver | `independent_check.py` |
| [textbook-estimate.png](textbook-estimate.png) | what strip theory sees and what it misses | `independent_check.py` |
| [network-sections.png](network-sections.png) | pressure on three sections the network never saw | `network.py` |
| [network-scores.png](network-scores.png) | its errors on 400 sections | `network.py` |
| [network-unsteady.png](network-unsteady.png) | the unsteady network at the flutter condition | `network.py` |
| [pressure-shapes.png](pressure-shapes.png) | the shapes behind the reduced-order model | `network.py` |
| [solver-checks.png](solver-checks.png) | the panel and vortex methods against theory | `network.py` |
| [static-load.png](static-load.png) | the network's pressure, and the wing it bends | `static_load.py` |
| [patran/model-in-patran.jpg](patran/model-in-patran.jpg) | the model open in Patran 2024.1 | screen recording, 9 December 2026 |
| [patran/constraint-forces.jpg](patran/constraint-forces.jpg) | [mistake 11](../MISTAKES.md#11-i-animated-forces-instead-of-motion) | screen recording, 9 December 2026 |
