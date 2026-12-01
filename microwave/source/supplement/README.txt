Reservoir memory in superconducting microwave resonators
Numerical supplement

All spectra and trial records are synthetic. Run from microwave/source using
Python 3 with NumPy and Matplotlib. The reference run uses Python 3.14.4,
NumPy 2.4.4, and Matplotlib 3.10.9. No SciPy installation is required.

    python3 -B supplement/simulate.py
    python3 -B supplement/pole_sweep.py
    python3 -B supplement/verify.py
    MPLCONFIGDIR="$PWD/build/mpl-cache" python3 -B supplement/figures.py
    python3 -B supplement/measurement_limits.py
    python3 -B supplement/array_limits.py
    python3 -B supplement/scan_drift.py
    MPLCONFIGDIR="$PWD/build/mpl-cache" python3 -B supplement/limits_figures.py
    latexmk -pdf -outdir=build paper.tex

The first two commands regenerate the CSV/JSON outputs beside these scripts.
figures.py regenerates the original linear spectra and detection figures and the
legacy circuit sketch. The manuscript uses chip_layout.pdf from limits_figures.py. Rebuilding the paper alone uses the archived figures and refs.bib.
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

Measurement limits (all frequencies in cyclic MHz unless indicated)

measurement_limits.py accepts calibration, delay, kerr, echo and loss_map
as optional run selections. With no arguments it generates the six CSV tables listed below in this directory. Each selection has a fixed
seed. The two delay files use the same starting seed for reproducibility.
  calibration_limits.csv, four_delay_limits.csv: 2400 independent null training
    pairs per layout, dwell, delay and precision; 2400 fresh pairs per exchange
    fraction. Use the threshold columns for the corresponding row. “absolute”
    requires both signed readings to clear the trained single-state guard;
    “relative” uses the paired difference. No postselection on large inversions.
    The per-visit one-pass delay is in ps, independent between ports. Rates use
    a common port-specific multiplier in both visits. The delay run includes
    three-tone records as a comparator.
  kerr_limits.csv: both quadratures of fitted gap minus the zero-drive gap for
    the same static detuning. The two columns are separate single-port drives.
    Both self- and cross-Kerr pulls use the instantaneous occupation of all
    four modes. The steady-state stopping tolerance is 1e-11 MHz; the doubled
    linear stability matrix must have all eigenvalues in the lower half-plane.
    The noiseless RMS and peak reciprocity residual are in field units.
    Noisy votes use the same quadrature variance as 0.30 s at -125 dBm/4 K,
    independent of power (at 4 K set dwell = 0.30 x 10^((-125-P_dBm)/10)).
    Counts of 32 paired records are repeated in the A/B rows of a condition.
  load_echo.csv: left physical drain, real positive carrier reflection and
    center-matched external width. The right moment is unchanged. The contour
    moments of the logarithmic derivative of the exact delayed determinant
    give the cyclic squared gap 2 sum(z_i^2) - (sum z_i)^2. Use the circle
    centered on -1.40i MHz, radius 0.95 MHz. NaN means it fails the two-root
    isolation check. No extrapolation to arbitrary carrier phases is assumed.
  loss_exchange.csv: 64 independent pairs per bare-linewidth step and
    exchange. A 1% static rate error affects only the tone estimate; a
    separate 3-kHz rms physical offset to each induced loss is shared by A/B.
    The joint guard is D > 1/24 and both accepted pole directions.
  loss_corners.csv: exact physical poles with induced-loss offsets at all
    corners of the specified per-visit box and other parameters nominal.

scan_drift.py generates scan_drift.csv and combined_trials.csv. Four
independent real FFT traces span each session at 20 Hz with zero DC; the
white control matches their point variance in expectation before the dwell
filter. A new draw is made for each pair. Within one protocol the same seeds
across amplitudes and orders reduce Monte Carlo comparison noise. The
three-tone and grid acquisitions occupy disjoint slots. Four on/off
calibrations per visit have their own drift and additive noise. Their loss
estimates are diagnostics, not a correction fed to the pole fitter.
Dwell means approximate quasi-static parameters; the model omits flux jumps,
intra-dwell dephasing, switch settling and reference-plane transfer errors.
  scan_drift.csv: 80 pairs per condition. Calibration samples take 30 s.
    Contrast biases without receiver noise and without scale errors isolate
    the drift contribution. The noisy relative and absolute decisions use
    fixed engineering cuts D > 1/24 and C_A > 1/48, C_B < -1/48. These
    differ from the trained thresholds of calibration_limits.csv.
    Median gap errors include final iterates of rejected fits. Reversals
    require both fits to pass. clock_diff_sd_uPhi is the standard deviation
    of the A-minus-B mean flux at the grid samples of the first trim.
    accepted_A, accepted_B and accepted_pairs count the records and pairs
    passing the fit checks before the directional decision; residual_rejected_pairs
    counts pairs with at least one residual at or above the white-noise cutoff.
  combined_trials.csv: individual full-exchange and equal-width ABBA pairs,
    including receiver noise, -135 dBm, 16.11 Hz/photon self-Kerr and twice
    that cross-Kerr, unit flicker amplitude, and random 1% static rate errors.
    Calibration slots are 63 s; reported contrast/gap outputs are device
    measurements. The readout assumes removal of direct-path delay.

limits_figures.py renders chip_layout.pdf, readout_limits.pdf and
load_controls.pdf into this directory. The latter two read the CSVs above.

array_limits.py regenerates array_limits.csv. The noiseless maximum complex
gap bias is evaluated for both exchange endpoints and inner detunings of 0
and 0.60 kHz. At -125 dBm the script brackets the weak-drive crossing in
10 Hz/photon increments and refines it by bisection. The steady-state pulls
depend on the product of Kerr coefficient and incident power. The script
also checks the resulting integer gap minimum directly at each tabulated
power, including the preceding integer when it exists. For the isolated
calibration it scales the design.json off/on occupations linearly with
power and allocates 600 Hz to the differential self-pull. The two limits
are conditional on these specified budgets and the assumed Kerr matrix.
