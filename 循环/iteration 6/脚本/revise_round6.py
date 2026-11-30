from pathlib import Path
p=Path('work/iteration-06/paper.tex');s=p.read_text()
def rep(a,b):
 global s
 assert s.count(a)==1,(a[:90],s.count(a));s=s.replace(a,b)
rep('The Kerr and phase-noise checks in Appendix~\\ref{app:nonlinear} concern mean response and do not establish a QFI bound for those extensions.',r'''The mean-response checks in Appendix~\ref{app:nonlinear} do not establish a QFI bound for those extensions. Separate finite-time output-state calculations are given below and in Appendix~\ref{app:outputqfi}; they retain the terminal-system trace and the distinction between observed and hidden environments.''')
needle='\n%======================================================================\n\\section{Parameter requirements for an implementation}'
new=r'''
\subsection{Finite-time output states with physical corrections}

To test the effects of Kerr terms, white dephasing and counter-rotating couplings on information carried by the field, we also evaluate complete output density operators in a specified prepared-state protocol. Initially mode 1 has coherent amplitude $0.3$, the other modes and the input fields are in vacuum, and no drive acts during the observation window. The parameter is the differential detuning, $\partial_\delta H=(\hat n_1-\hat n_2)/2$. The Kerr and dephasing terms are those of Eq.~\eqref{eq:extendedmaster}. Beyond the RWA we add the common laboratory frequency and the coordinate-coupling pair terms of Appendix~\ref{app:cr}, keeping the bare local vacuum jumps fixed. This last choice defines a quantum Markov model; it does not derive the dressed dissipation of an actual circuit.

The finite-time QFI $\mathcal I(T)$ must be distinguished from the steady-state rate $F_Q$ in Proposition~\ref{prop:noise}. We trace out the terminal system and the unobserved phase environment, retain all amplitude-output temporal modes, and then trace out the unmeasured amplitude channels to obtain the full mixed output state of port 1. A vacuum loss channel of efficiency $\eta_{\rm det}$ models collection and detection loss. These operations give
\begin{equation}
 \mathcal I_{p,\eta_{\rm det}}\le\mathcal I_p
 \le\mathcal I_{\rm amp}\le\mathcal I_{\rm all}\le\mathcal I_{\rm joint},
 \label{eq:outputordering}
\end{equation}
where ``all'' includes the formal phase-bath outputs and ``joint'' additionally retains the terminal system. The distinction matters when those degrees of freedom cannot be measured~\cite{Gammelmark2014,Yang2023,Yang2026}. Table~\ref{tab:outputqfi} reports field-state QFIs, not values inferred from first moments. The methods and convergence checks are in Appendix~\ref{app:outputqfi}. These calculations treat the stated finite-time models, including a case with all three corrections present. They neither prove the bandwidth-uniform rate bound for nonlinear sensing nor establish that homodyne detection attains these non-Gaussian output QFIs. The non-RWA preparation and its energy cost also depend on the chosen microscopic model.

\begin{table*}[t]
\caption{Finite-time output QFI for the specified ring-down protocol at the nominal E1 controls, $r=10$, $K_1=K_2=1$, $(\gamma_{\phi,1},\gamma_{\phi,2})=(0.1,0.2)$ and initial coherent amplitude $0.3$. All quantities use $J$ units. The amplitude and single-port density matrices retain eight time bins with a maximum of three total excitations; the phase bath and terminal system are traced out. The all-environment column uses the continuous-time two-sided master equation at system cutoff three and includes the phase-bath output. Different observation windows are specified explicitly; the rows do not compare sensor performance at equal resources. The non-RWA row is a numerical test of the fixed bare-jump model, not a device prediction.}
\label{tab:outputqfi}
\begin{ruledtabular}
\begin{tabular}{cccccc}
Model & $JT$ & $\mathcal I_{\rm amp}$ & $\mathcal I_p$ & $\mathcal I_{p,\eta_{\rm det}=1/2}$ & $\mathcal I_{\rm all}$\\
\hline
RWA & $0.3$ & $1.23619\times10^{-3}$ & $1.19290\times10^{-3}$ & $5.97454\times10^{-4}$ & $1.28674\times10^{-3}$\\
Non-RWA, $\omega_0/J=50$ & $0.05$ & $1.79105\times10^{-5}$ & $1.77810\times10^{-5}$ & $8.89490\times10^{-6}$ & $1.82282\times10^{-5}$
\end{tabular}
\end{ruledtabular}
\end{table*}
'''
rep(needle,new+needle)
# Add a clearly conditional empirical-design calculation, not an experimental claim.
needle='\n\\textit{Cavity magnonics.}'
new=r'''

A parameterized multi-tone calibration test further separates bandwidth from control drift. Interleaving calibrated complex reflections at $\omega/J=-2,0,2$ provides an additional constraint because $\Sigma_r(0)=-iS$ is independent of bandwidth on the fixed-$S$ path. Appendix~\ref{app:drift} treats unknown constant detuning and loss offsets, block-averaged Ornstein--Uhlenbeck (OU) drift, shot noise and optional gain and local-oscillator phase errors. In one linear passive benchmark at $r=100$, 60 tone integrations with $10^6$ incident photons each, flux $0.01J$, $\eta_{\rm det}=0.5$, assumed $(\sigma_d,\sigma_\eta)=(0.005,0.0025)$ and correlation time $J\tau_c=10^7$ give a local relative standard deviation of $3.29\%$ for $\eps$. Fitting two additional constant gain and phase offsets changes this to $5.47\%$. Adding assumed OU gain noise of standard deviation $0.005$ and phase noise of $0.01$ rad at the same correlation time raises it to $10.9\%$. The acquisition uses $6\times10^7$ photons and lasts about $955$ s for $J/2\pi=1$ MHz, before calibration and other overheads. These are predictions of a local classical noise model, not measured drift levels, QFI values or a demonstration of simultaneous nonlinear quantum sensing. The benchmark assumes a calibrated low-power linear response; Kerr shifts and phase-bath output noise require the separate quantum model rather than the vacuum shot-noise replacement alone.
'''
rep(needle,new+needle)
# Update conclusion without claiming a uniform nonlinear theorem.
rep('These results do not extend the QFI theorem to Kerr or dephasing noise.',r'''The finite-time output-state calculations of Appendix~\ref{app:outputqfi} include Kerr terms, white dephasing, counter-rotating couplings and detection loss within specified models; they do not extend the uniform steady-state QFI theorem to these corrections.''')
rep('general colored phase noise in a coupled system, nonlinear quantum sensing,','general colored phase noise in a coupled system, a general nonlinear steady-state QFI rate,')
needle='and the implementation parameters of Sec.~\\ref{sec:platforms} remain to be tested experimentally.'
rep(needle,'and the implementation parameters and drift spectra of Sec.~\\ref{sec:platforms} remain to be measured in an actual device. The multi-tone study is a parameterized calibration test, not a substitute for those measurements.')
# New appendix: field-only fidelity, explicit hidden-bath trace, and numerical scope.
needle='\n\\subsection{Local statistical validation of pole extraction}'
new=r'''
\subsection{Finite-time quantum output states}\label{app:outputqfi}

We use a parameter-independent pure initial system state and vacuum input fields, with the system understood to include the auxiliary mode. For a fixed set of jumps $J_\mu$, the two-sided master equation~\cite{Gammelmark2014,Yang2023} is
\begin{equation}
\begin{aligned}
 \dot X={}&-i(H_+X-XH_-) +\sum_\mu J_\mu XJ_\mu\dg\\
 &-\tfrac12\sum_\mu(J_\mu\dg J_\mu X+XJ_\mu\dg J_\mu),
\end{aligned}
 \label{eq:twosided}
\end{equation}
where $H_\pm=H_{\delta\pm h/2}$ and $X(0)=|\psi_0\rangle\langle\psi_0|$. Writing $|\Psi_\pm\rangle$ for the joint system--environment states gives $X=\tr_{\rm env}|\Psi_+\rangle\langle\Psi_-|$. Uhlmann's theorem then gives the root fidelity of the complete environment alone as
\begin{equation}
 f_{\rm all}(h,T)=\|X(T)\|_1,\qquad
 \mathcal I_{\rm all}=8\lim_{h\to0}\frac{1-f_{\rm all}(h,T)}{h^2}.
 \label{eq:outputfidelity}
\end{equation}
Using $|\tr X|$ instead computes the pure joint-state fidelity and retains information in the terminal system. Including phase jumps in Eq.~\eqref{eq:twosided} retains their environment in $\mathcal I_{\rm all}$; it does not compute the field QFI after that environment is discarded~\cite{Yang2026}. The QFI of the terminal intracavity density matrix is another distinct quantity.

For the actual amplitude-output subsystem we therefore construct the joint system--field state explicitly in a truncated Fock basis. Each of $N$ time bins contains a fresh vacuum mode for each of the three amplitude channels. A symmetric sequence of system evolution, white-phase evolution, loss collisions, white-phase evolution and system evolution approximates the continuous dynamics. The system and phase half steps have durations $\Delta t/2$, with $\Delta t=T/N$. In a number basis, tracing over the phase environment applies the exact half-step map
\begin{equation}
 \rho_{\boldsymbol n,\boldsymbol m}\mapsto
 e^{-\frac{\Delta t}{2}\sum_j\gamma_{\phi,j}(n_j-m_j)^2}
 \rho_{\boldsymbol n,\boldsymbol m}.
\end{equation}
This map acts on the system jointly with all retained field modes. Each fresh-bin beam splitter has $\cos\vartheta_j=e^{-d_j\Delta t}$ with $(d_1,d_2,d_3)=(3,1,r/2)$. Tracing the terminal system yields $\rho_{\rm amp}(\delta,T)$; tracing the other amplitude channels yields $\rho_p$. Applying independent vacuum beam-splitter loss to the remaining temporal modes yields $\rho_{p,\eta_{\rm det}}$. The construction preserves positivity and trace at each finite step. A maximum total-excitation cutoff regularizes the system and emitted fields; convergence must be checked because counter-rotating terms do not conserve excitation number.

For each reduced output state we evaluate the symmetric logarithmic derivative QFI without a Gaussian or first-moment closure,
\begin{equation}
 \mathcal I=2\sum_{\lambda_j+\lambda_k>0}
 \frac{|\langle j|\partial_\delta\rho|k\rangle|^2}{\lambda_j+\lambda_k},
 \label{eq:sldoutput}
\end{equation}
where $\rho|j\rangle=\lambda_j|j\rangle$. The derivative is centered with step $0.002$, and denominators below $10^{-11}$ are omitted only after checking sensitivity to the support threshold. No substantial negative eigenvalue is clipped. The tests compare thresholds $10^{-10}$--$10^{-12}$ and halve the derivative step; in the stated RWA check the relative QFI changes are below $10^{-7}$, well below the time-bin error.

At cutoff three, increasing the bins from four to eight changes the QFIs reported in Table~\ref{tab:outputqfi} by less than $1\%$ in each case. At four bins, raising the cutoff from three to four changes them by less than $0.06\%$. Two-, four- and eight-bin values show the expected approach with second-order time steps in the non-RWA test; a separate RWA calculation at cutoff two uses up to 16 bins. These are observed convergence checks, not certified bounds on the continuum or infinite-Fock-space error. The non-RWA row uses $\omega_0/J=50$ to permit a resolved short-window test; it is not an extrapolation to the proposed microwave frequencies. Continuous-time all-environment calculations at $\omega_0/J=500,5000$ and system cutoffs three and four are also provided, but are only upper bounds on the accessible output when the phase environment is hidden.

An independent benchmark starts a single damped mode in $|1\rangle$, with amplitude rate $\kappa$ and a frequency parameter. Let $P=1-e^{-2\kappa T}$ and $m_j=\int_0^T2\kappa t^j e^{-2\kappa t}\,dt$. The output is a mixture of vacuum and a single emitted temporal mode, and its exact QFI is $4(m_2-m_1^2/P)$. For $\kappa=0.7$, $T=0.9$, Eq.~\eqref{eq:outputfidelity} gives $0.1789764$, while the joint-state value is $0.4178209$. The explicit time-bin density matrix also agrees with its discrete single-photon formula. Without hidden phase channels, the three-mode collision result converges to the trace-norm result. Partial tracing and detector loss obey Eq.~\eqref{eq:outputordering}; in the single-photon benchmark a loss of efficiency $\eta$ scales the field QFI by $\eta$.

These calculations assume vacuum amplitude inputs, white phase jumps, the specified prepared state, fixed local dissipators and a finite observation window. The non-RWA initial bare coherent state and vacuum need not be a ground-state preparation of a coupled device. Their preparation energy and the physical bath spectrum require a microscopic circuit model. Neither thermal or colored phase environments nor a uniform nonlinear steady-state rate is established by these tests.
'''
rep(needle,new+needle)
# New drift appendix: continuous drift must be averaged over the actual integration window.
needle='\n\\subsection{Uniform response bound, Eq.~\\eqref{eq:respbound}}'
new=r'''
\subsection{Parameterized drift and multi-tone calibration}\label{app:drift}

We assume that the measured complex reflection is $S_{pp}(\omega)=1-2iD_{pp}\chi_{pp}(\omega)$ and interleave the frequencies $(-2,0,2)J$ for 60 integrations. The local mean Jacobian $J$ has columns for $\eps$, $d$ and $\eta$; the derivative with respect to $\eta$ includes its effect on $D_{pp}$. Independent vacuum heterodyne noise has variance $1/(2\eta_{\rm det}n_{\rm in})$ in each normalized real quadrature. With incident flux $\mathcal P$, the integration time is $T_m=n_{\rm in}/\mathcal P$, rather than an independently fixed time. Unknown constant control offsets are fitted, while the zero-mean OU drift variances and correlation time are assumed known.

For a stationary unit-variance OU covariance $e^{-|t-s|/\tau_c}$, the covariance of averages over successive nonoverlapping intervals is
\begin{equation}
\begin{aligned}
 R_0&=\frac{2\tau_c}{T_m}-\frac{2\tau_c^2}{T_m^2}(1-e^{-T_m/\tau_c}),\\
 R_k&=\frac{\tau_c^2}{T_m^2}(1-e^{-T_m/\tau_c})^2
 e^{-(k-1)T_m/\tau_c},\quad k\ge1.
\end{aligned}
 \label{eq:oublock}
\end{equation}
Thus short-correlation drift is averaged within an integration; treating one average as an instantaneous drift sample would overstate its variance. We propagate this covariance through the local mean derivatives to form $K$ and freeze it at the nominal parameters. The classical local information is $\mathcal J=J^TK^{-1}J$. For nuisance parameters $c$, the information for $\eps$ after fitting them is
\begin{equation}
 \mathcal J_{\eps|c}=\mathcal J_{\eps\eps}
 -\mathcal J_{\eps c}\mathcal J_{cc}^{-1}\mathcal J_{c\eps}.
\end{equation}
This is a specified Gaussian statistical model, not the quantum Fisher matrix. The multi-tone Jacobian has rank three, unlike the squared-splitting-only Jacobian. Optional columns for a constant gain and phase give rank five; OU gain and phase fluctuations are propagated into $K$ separately.

The accompanying data scan $n_{\rm in}=10^3$--$10^6$, $J\tau_c=10^3$--$10^9$ and control-drift standard deviations $\sigma_d=0.001$--$0.02$, with $\sigma_\eta=\sigma_d/2$. In the three-parameter example quoted in Sec.~\ref{sec:platforms}, 4000 local Gaussian simulations give an RMS error divided by the predicted standard deviation of $1.020$. Exact noiseless reflection calculations for the tested finite offsets give local linearization remainders below $0.16\%$ and bandwidth bias below $0.022\%$ of the nominal $\eps$. These checks validate the assumed local calculation, not the assumed OU spectrum. In particular, nonstationary drift, additional device parameters, unknown drift hyperparameters and nonlinear field fluctuations require a different likelihood. The quoted acquisition times exclude preparation, frequency settling and independent calibration overheads; no measured drift spectrum or experimentally achieved precision is supplied.
'''
rep(needle,new+needle)
needle='five round-five tests check the singular-loss response and QFI bounds, exclusion of a dark mode, control-error propagation, local splitting ambiguity and a deterministic discriminant-error bound;'
rep(needle,needle+' seven additional tests check the finite-time output-state methods, partial traces, detector loss and the multi-tone drift model;')
needle='The new resolvent extension and calibration analysis are not included in those Lean proofs.'
rep(needle,'The resolvent extension, calibration analysis, finite-time output-state calculations and drift study are not included in those Lean proofs.')
p.write_text(s)
p=Path('work/iteration-06/refs.bib');s=p.read_text();assert 'Gammelmark2014' not in s
s+=r'''
@article{Gammelmark2014,
  author = {Gammelmark, S{\o}ren and M{\o}lmer, Klaus},
  title = {Fisher Information and the Quantum {Cram\'er--Rao} Sensitivity Limit of Continuous Measurements},
  journal = {Phys. Rev. Lett.}, volume = {112}, pages = {170401}, year = {2014},
  doi = {10.1103/PhysRevLett.112.170401}}
@article{Yang2023,
  author = {Yang, Dayou and Huelga, Susana F. and Plenio, Martin B.},
  title = {Efficient Information Retrieval for Sensing via Continuous Measurement},
  journal = {Phys. Rev. X}, volume = {13}, pages = {031012}, year = {2023},
  doi = {10.1103/PhysRevX.13.031012}}
@article{Yang2026,
  author = {Yang, Dayou and Ketkar, Moulik and Audenaert, Koenraad and Huelga, Susana F. and Plenio, Martin B.},
  title = {Quantum {Cram\'er--Rao} Precision Limit of Noisy Continuous Sensing},
  journal = {Phys. Rev. Lett.}, volume = {136}, pages = {070802}, year = {2026},
  doi = {10.1103/ltfw-4fwn}, eprint = {2504.12400}, archivePrefix = {arXiv}}
'''
p.write_text(s)
print('Added scoped finite-time output-state and parameterized drift sections; three references.')
