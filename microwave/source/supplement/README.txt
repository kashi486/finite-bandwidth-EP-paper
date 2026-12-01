Reservoir memory in superconducting microwave resonators
Numerical supplement

All spectra and trial records are synthetic. Run from microwave/source using
Python 3 with NumPy and Matplotlib. The reference run uses Python 3.14.4,
NumPy 2.4.4, and Matplotlib 3.10.9. No SciPy or optical manuscript files
are required.

    python3 -B supplement/simulate.py
    python3 -B supplement/pole_sweep.py
    python3 -B supplement/verify.py
    MPLCONFIGDIR="$PWD/build/mpl-cache" python3 -B supplement/figures.py
    latexmk -pdf -outdir=build paper.tex

The first two commands regenerate the CSV/JSON outputs beside these scripts.
The figure script consumes those outputs and writes the three vector PDFs next
to paper.tex. Rebuilding the paper alone uses the archived figures and refs.bib.
The estimator uses local nonlinear optimization. Different numerical libraries
can give slightly different convergence counts.

Conventions and files

circuit.py uses cyclic MHz for the entire frequency-domain calculation.
Multiplying its Hamiltonian by 2 pi times 1e6 gives rad/s. Negative imaginary
pole parts are amplitude decay rates with a minus sign. Energy linewidths in
MHz are minus twice the imaginary pole parts. The exchange coordinate u
is +1 in A, -1 in B and 0 at equal widths. In a partial exchange the two
settings use +f and -f.

simulate.py (seed 321670)
  design.json        Field maxima and their offsets on a 2.5-kHz grid,
                     center reflection, photon occupations (row = resonator,
                     column = driven port), and isolated loss calibration cost.
  spectra.csv        Complex reflections and transmission against cyclic MHz.
                     Reciprocity gives S12 = S21 for these noiseless records.
  poles.csv          All four complex poles sorted by damping, squared slow
                     gap and leading prediction at 161 exchange settings.
                     At degeneracy the root order within a pair is arbitrary.
  tolerances.csv     Smaller first-crossing magnitude for either sign of each
                     perturbation. Pole errors use a complex modulus in MHz^2.
                     Port errors use the real moment contrast. The I/Q cross
                     feedthrough rows vary an additive constant in both cross
                     channels in the indicated quadrature. They describe a
                     single background component, not a general error box.
  detection.csv      Independent calibration-null training and test draws for
                     each dwell. Per condition there are 12000 PAIRS. Counts
                     refer to prespecified direction A then B. The load_step
                     control keeps the auxiliary widths fixed and changes
                     physical left probe loading by -1% in the second record.

pole_sweep.py (seed 601237) and pole_estimator.py
  joint_corners.csv  Six signs in column order J, k1, Delta1, GammaL, deltaL,
                     stray cL--a2. Magnitudes are 0.5, 1.5, 0.75, 0.5, 5 and
                     1 kHz. Both endpoints use the same set of 64 corners.
  example_sweeps.csv All 94 complex two-port samples from trial 0 of each
                     setting, including the two independent control repeats.
  pole_fit_trials.csv
                     400 records each in A, B, control1 and control2. Pair A
                     and B (or the two controls) by trial number. True and fit
                     columns are squared gaps in MHz^2. The rms is per field
                     quadrature. Accepted means the fit passes convergence,
                     stability, pole ordering and noise-residual checks.
                     Orientation -1 is decay dominated, +1 frequency
                     dominated, 0 inconclusive or rejected. All trials remain
                     in the denominator.
  pole_fit.json      Central 95% sampling ranges including failed trials,
                     corner shifts, acceptance and orientation counts, and
                     paired recovery for the exchange and stationary control.

verify.py independently checks both slow and fast poles via the quartic, its
perfect-square factorization in the control, the wide-band limit, and the
three- and four-tone formulas with detuned auxiliaries and unequal port scales.
The simulation also checks reciprocity through the full Green function and
passivity of the two-port submatrix. Sampled corners, Gaussian noise models
and white-noise integration times do not give a device-independent tolerance
guarantee. Characterization of the cold circuit supplies these inputs.
