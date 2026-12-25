# Resources

What each source was used for.

## Where the project started

* **N. Tsushima, K. Saitoh, H. Arizono and K. Nakakita, Structural and aeroelastic studies of wing model with metal additive manufacturing for transonic wind tunnel test by NACA 0008 example, *Aerospace* 8(8), 200 (2021).** A 3-D-printed
  metal wing with the same section, analysed with MSC Nastran and tested in a transonic wind tunnel. Free to read: [doi:10.3390/aerospace8080200](https://doi.org/10.3390/aerospace8080200)
* **R. J. Beaubien, F. Nitzsche and D. Feszty, Time and frequency domain flutter solutions for the AGARD 445.6 wing, *International Forum on Aeroelasticity and Structural Dynamics* (2005).** Where the doublet lattice stops being enough: shock waves near Mach 1. This wing flutters at Mach 0.30, well below that.

## Flutter and aeroelasticity

* **R. L. Bisplinghoff, H. Ashley and R. L. Halfman, *Aeroelasticity*, Dover (1996; first published 1955).** The equations of a bending and twisting wing, strip theory, divergence.
* **T. Theodorsen, *General Theory of Aerodynamic Instability and the Mechanism of Flutter*, NACA Report 496 (1935).** The exact unsteady lift of a flat plate. It is the yardstick for the vortex method and
  the doublet lattice, and the core of [`strip.py`](flutterlab/strip.py). [Free at NASA](https://ntrs.nasa.gov/citations/19930090935).
* **H. J. Hassig, An approximate true damping solution of the flutter equation by determinant iteration, *Journal of Aircraft* 8(11), 885–889 (1971).** The p-k method. [doi:10.2514/3.44311](https://doi.org/10.2514/3.44311)

## Divergence

* **F. W. Diederich and K. A. Foss, *Charts and Approximate Formulas for the Estimation of Aeroelastic Effects on the Loading of Swept and Unswept Wings*, NACA Technical Note 2608 (1952).** It leaves
  chordwise bending ("elastic camber") out, says so, and reports divergence tests on flat plates in which it made no obvious difference. [Free at NASA](https://ntrs.nasa.gov/citations/19930083348)
* **L. W. Rehfield, S. Chang and P. J. Zischka, *Modeling and Analysis Methodology for Aeroelastically Tailored Chordwise Deformable Wings*, NASA CR-189620 (1992).** The other extreme: composite wing boxes laid up so that bending
  arches them on purpose, for more lift. [Free at NASA](https://ntrs.nasa.gov/citations/19920021061)

## The doublet lattice and the spline

* **E. Albano and W. P. Rodden, A doublet-lattice method for calculating lift distributions on oscillating surfaces in subsonic flows, *AIAA Journal* 7(2), 279–285 (1969).** The method.
* **W. P. Rodden, J. P. Giesing and T. P. Kálmán, Refinement of the nonplanar aspects of the subsonic doublet-lattice lifting surface method, *Journal of Aircraft* 9(1), 69–73 (1972).** The form of the kernel function used in
  [`dlm.py`](flutterlab/dlm.py). [doi:10.2514/3.44322](https://doi.org/10.2514/3.44322)
* **M. Blair, *A Compilation of the Mathematics Leading to the Doublet Lattice Method*, WL-TR-92-3028 (1992).** Every step of the derivation, from the wave equation to the matrix. The place to start.
* **B. Laschka, Zur Theorie der harmonisch schwingenden tragenden Fläche bei Unterschallströmung, *Zeitschrift für Flugwissenschaften* 11, 265–292 (1963).** The exponential fit used inside the kernel integral.
* **R. L. Harder and R. N. Desmarais, Interpolation using surface splines, *Journal of Aircraft* 9(2), 189–191 (1972).** The infinite-plate spline. [doi:10.2514/3.44330](https://doi.org/10.2514/3.44330)

## Reading modes out of a motion

* **J.-N. Juang and R. S. Pappa, An eigensystem realization algorithm for modal parameter identification and model reduction, *Journal of Guidance, Control, and Dynamics* 8(5), 620–627 (1985).** [`ring_modes`](analysis/kick.py) is a short version of it.
  [doi:10.2514/3.20031](https://doi.org/10.2514/3.20031)

## The pressure solvers

* **J. L. Hess and A. M. O. Smith, Calculation of potential flow about arbitrary bodies, *Progress in Aerospace Sciences* 8, 1–138 (1967).** The panel method. [doi:10.1016/0376-0421(67)90003-6](https://doi.org/10.1016/0376-0421%2867%2990003-6)
* **J. Katz and A. Plotkin, *Low-Speed Aerodynamics*, 2nd ed., Cambridge University Press (2001).** Chapter 13: the vortex method that marches in time.

## The networks

* **P. Holmes, J. L. Lumley and G. Berkooz, *Turbulence, Coherent Structures, Dynamical Systems and Symmetry*, Cambridge University Press (1996).** Proper orthogonal decomposition: how 19 shapes can stand in for 3,000 pressure fields.
* **F. Pedregosa and others, Scikit-learn: machine learning in Python, *Journal of Machine Learning Research* 12, 2825–2830 (2011).** The library that trained them.

## Software

* **MSC Nastran 2024.1** and **Patran 2024.1 with FlightLoads.** The *Aeroelastic Analysis User's Guide* explains SOL 145 and 146; the *Quick Reference Guide* has every card.
* **NumPy, SciPy, Matplotlib** for everything in `analysis/`; **scikit-learn** to train the networks; **Pillow** for the animation; **pytest** for the tests.
* **[pyNastran](https://github.com/SteveDoyle2/pyNastran)** to read Nastran's binary files, and as a second opinion on the decks.
* **Claude**, an AI assistant, helped write the Python ([how this was made](README.md#how-this-was-made)).
