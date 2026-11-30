Four optical resonators, iteration 8. The manuscript uses REVTeX 4.2.
Build: latexmk -pdf paper.tex. The three figure PDFs are supplied.
Python 3, NumPy and Matplotlib are required to regenerate the results.
Run in this directory. Frequencies are in units of J. All optical data are simulated.

Round 7 calculations and figures:
python3 verify.py > poles.json
python3 exchange.py > exchange.json
python3 audit.py > audit.json
python3 fourtone.py > fourtone.json

Round 8 calculations and figure, in order:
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
then python3 plot9.py and latexmk -pdf paper.tex. Requires NumPy and Matplotlib.
round9.py checks the reduced response against direct eight-mode inversion with
unequal physical loading, checks four-tone loading recovery, and writes
thresholds9.json and sweep9.csv. All previous files are retained as inputs
or historical results. A is the one-sided exchange amplitude, f=6A.
Rates are fractions of all N independent profiles at each test point.
lo and hi are simultaneous bounds. old_gate_rate retains the new sign-score
threshold but restores the ideal-device held-out residual cutoff.
