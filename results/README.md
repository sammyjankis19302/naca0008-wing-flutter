# Results

Small tables, written by the scripts in [`analysis/`](../analysis) and read by the figures and the tests. Nothing here is typed by hand.

| table | holds | made by |
|---|---|---|
| [wing.csv](wing.csv) | area, mass and stiffness of the section | `wing_model.py` |
| [modes.csv](modes.csv) | seven natural frequencies: three meshes, the independent solver, beam theory | `modes.py` |
| [flutter_points.csv](flutter_points.csv) | every speed at which stability changes, in every run | `flutter.py` |
| [flutter_curves.csv](flutter_curves.csv) | damping, frequency and eigenvalue of three branches from 20 to 220 m/s | `flutter.py` |
| [flutter_mode.csv](flutter_mode.csv) | how much of each natural mode is in the flutter mode | `flutter_mode.py` |
| [flutter_phase.csv](flutter_phase.csv) | height and twist along the span, and the delay between them | `flutter_mode.py` |
| [divergence.csv](divergence.csv) | divergence speeds with straight sections, with other Poisson's ratios, and for the wing as it is | `divergence.py` |
| [arching.csv](arching.csv) | how much the sections arch in Nastran's first bending mode | `divergence.py` |
| [kick.csv](kick.csv) | frequency and damping of the kicked wing, next to SOL 145 | `kick.py` |
| [shake.csv](shake.csv) | peaks of the response to shaking | `shake.py` |
| [box_pressures.csv](box_pressures.csv) | peaks of the pressure on six boxes | `shake.py` |
| [network.csv](network.csv) | scores of the networks and of the solvers that taught them | `network.py` |
| [static_load.csv](static_load.csv) | lift, tip deflection and twist under the network's pressure | `static_load.py` |
| [check_modes.csv](check_modes.csv), [check_flutter.csv](check_flutter.csv), [check_static.csv](check_static.csv) | the independent solver's answers | `independent_check.py` |
