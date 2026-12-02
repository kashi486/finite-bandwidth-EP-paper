Numerical supplement: port measurement of the self-energy derivative contrast

Run the following commands from this directory with Python 3 and NumPy.
Matplotlib is also required by the plotting programs. See the reproduction
sequence below to regenerate the archived simulation tables.

  export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
  python3 -B paired_check.py > paired_recomputed.csv
  python3 -B checks.py > numerical-checks.txt

paired_check.csv is the reference for paired_recomputed.csv. Its first 82 rows
cover the two drift levels on all 41 amplitudes. Its last six rows halve one
nuisance scale at a time. T and D share acquisitions and a validation gate.
The six rate columns are integer counts divided by 8192. Floating-point cutoff
values may differ slightly across numerical libraries.

checks.py reads paired_check.csv and sweep9.csv. It writes
joint_bounds_recomputed.csv for comparison with joint_bounds.csv. Each of the
738 rows identifies a drift level, exchange fraction, decision rule and
hypothesis, and gives the count, rate and two simultaneous interval endpoints.
The archived lo/hi columns in sweep9.csv use the earlier 492-interval family.

In numerical-checks.txt, "Fisher" lines give each tone grid, finite-difference
step and local standard-deviation bound. On each four-tone grid the first
two lines use known rates and the next two fit both rates. "chip" lines list
exchange power and the two stationary false-alarm fractions, in that order.
These simulations fix the chip offsets and all four backscattering phases.
"scale" lines give the static half-width, predicted crossing, sampled exchange
fraction and empirical detection rate. For half-width 0.005 the rows at 0.500
and 0.525 give the two additional points reported in the calibration section.
The script also prints the order-statistic bound, pole slopes and direct-path
tolerances. Frequencies are in units of J.

To typeset the paper, run latexmk -pdf -outdir=build paper.tex from the
manuscript source directory. The tested class is REVTeX 4.2f (2022/06/05).
The reference list is typeset directly in paper.tex. The archived refs.bib and
BibTeX are not used by this manuscript. Running the numerical checks is a
separate step and does not affect typesetting.

Additional exchange controls and figure data
--------------------------------------------
drive_controls.py uses the same device model, random draws and validation
protocol as round9.py. With the original strong-drift cutoffs it changes one
quantity in the second acquisition of the equal-storage control, or widens
the static loading distribution in both acquisitions. loading_step is the
change in the right-minus-left fractional rate difference; gain_step and
phase_step (radians) refer to one pass on the left bus. loss_step is a
fractional change in left induced amplitude loss; detuning_step is in J.
The final three rows repeat the four-tone training with a difference score
and test the ideal three-tone residual gate. Run
  python3 -B drive_controls.py > drive_controls_recomputed.csv
and compare the counts with drive_controls.csv. exchange_counts.dat is the
wide-format plot table for the exchange figure; its alarm columns take the
larger of the two stationary counts in joint_bounds.csv.

Reproduction sequence (run here)
--------------------------------

python3 verify.py > poles.json
python3 exchange.py > exchange.json
python3 audit.py > audit.json
python3 fourtone.py > fourtone.json

Known-loading simulations, in order:
OPENBLAS_NUM_THREADS=1 python3 round8.py
OPENBLAS_NUM_THREADS=1 python3 confirm8.py > confirm8.json
python3 plot8.py

round8.py performs four-mode limit, interpolation and Schur-complement checks.
It writes thresholds.json and stress.csv. Each CSV row gives fractions of all
pairs and standard errors clustered by simulated device profile. Raw uses the
contrast alone. Rejected is the fraction failing the held-out field check.
Accepted_detection adds that field check to the contrast. Target_validated
uses the sign and amplitude in each setting together with the field check.
The 'swap' column gives the hypothesis (1 means a physical exchange).
'b' is the scattering magnitude divided by J, 'amp' is the dimensionless
single-pass background slope and 'sigma' is three-tone field noise per
quadrature. confirm8.json contains the independent confirmation, stationary
unequal-linewidth controls and noiseless time-domain pole checks.

Iteration 9. Run OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 round9.py
then python3 plot9.py. Requires NumPy and Matplotlib.
round9.py checks the reduced response against direct eight-mode inversion with
unequal physical loading, checks four-tone loading recovery, and writes
thresholds9.json and sweep9.csv. All previous files are retained as inputs
or historical results. A is the one-sided exchange amplitude, f=6A.
Rates are fractions of all N independent profiles at each test point.
lo and hi are simultaneous bounds. old_gate_rate retains the new sign-score
threshold but restores the ideal-device held-out residual cutoff.

Run python3 -B optical_limits.py for the analytic and numerical checks of the precision budgets. Plotting programs write their PDF files in the working directory. The manuscript uses the supplied poles.pdf and bias.pdf in its source directory, and the exact count table supplement/exchange_counts.dat. The supplementary text uses background.pdf in the source directory.
