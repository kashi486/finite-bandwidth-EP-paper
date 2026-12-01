Reservoir memory in superconducting microwave resonators
Numerical supplement

All spectra and trial records are synthetic. Run from microwave/source using
Python 3 with NumPy and Matplotlib. The reference run uses Python 3.14.4,
NumPy 2.4.4, and Matplotlib 3.10.9. No SciPy installation is required.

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
settings use the positive and negative values of the exchange fraction.

simulate.py (seed 321670)
  design.json        Field maxima and their offsets on a 2.5-kHz grid,
                     center reflection, photon occupations (row = resonator,
                     column = driven port), isolated occupations and calibration times
                     with receiver, probe-rate and reference-gain uncertainties.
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
                     physical left probe loading by -1% in the second record. At
                     300 ms the same thresholds are applied to independent
                     repeats with -0.1% and -0.3% loading steps.

pole_sweep.py (seed 601237) and pole_estimator.py
  joint_corners.csv  One row per corner and endpoint (1024 corners each).
                     Sign order: J, k1, k2, Delta1, GammaL, GammaR, deltaL,
                     deltaR, stray cL--a2, stray cR--a1. Half-widths in cyclic
                     kHz: 0.40, 1.20, 1.20, 0.60, 0.40, 0.40, 4, 4, 0.80, 0.80.
                     Delta2 is the frequency origin.
  example_sweeps.csv Trial zero for each condition. Each two-port record has
                     94 device rows and two band-edge reference rows.
  pole_fit_trials.csv
                     400 independent records per condition. Pair the first and
                     second settings by trial index. fit_real and fit_imag are
                     the final slow squared gap in cyclic MHz squared, including
                     the last iterate for a rejected fit. rms is per quadrature.
                     Orientation is -1 (decay), +1 (frequency), or 0 (rejected
                     or without a resolved direction). Figure 3 uses only A/B.
  pole_fit.json      Marginal 2.5%, 50%, 97.5% quantiles for accepted fits,
                     corner shifts, record counts and paired decisions. Each
                     reported paired recovery rate counts all attempted pairs.

The principal A/B records use independent uniform offsets on both sides.
control1/2 repeat the equal-width circuit. lossA/B add +/-125 kHz to k1
at equal widths. normal1/2/5 have independent Gaussian offsets whose standard
deviations are the indicated multiple of the uniform half-widths. longA/B
and longControl1/2 repeat the exchange and stationary tests with a 3-s dwell
instead of 0.30 s. matched1/2 repeat an unequal-width circuit with identical
self-energy derivatives and a slow double root tuned via k1. packageA/B add
one mode at 6-4i MHz coupled to a2 at 0.20 MHz. slopeA/B allow the left
auxiliary linewidth to vary linearly by +/-2% across the measured band.
The four-mode fitter is unchanged in the two mismatch tests.

All records include a common reciprocal gain and a 20-ps rms one-pass delay
per port, an unfitted reflection echo and residual electronic cross feedthrough.
The four-pole fit uses regular quadratic denominators for both pairs and
independent complex affine backgrounds. Open and isolation reference samples
with independent receiver noise at the band edges constrain those backgrounds.
Their transfer to the chip is assumed stable over each record.

verify.py independently checks both slow and fast poles via the quartic, its
perfect-square factorization in the control, the wide-band limit, and the
three- and four-tone formulas with detuned auxiliaries and unequal port scales.
The simulation also checks reciprocity through the full Green function and
passivity of the two-port submatrix. Sampled corners, Gaussian noise models
and white-noise integration times do not give a device-independent tolerance
guarantee. Characterization of the cold circuit supplies these inputs.
