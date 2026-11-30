from pathlib import Path
p=Path('work/iteration-02/paper.tex');s=p.read_text()
def rep(a,b):
 global s
 assert s.count(a)==1,(a[:70],s.count(a));s=s.replace(a,b)
a=s.index('The leading correction from counter-rotating terms');b=s.index('\n\n',a)
s=s[:a]+r'''Counter-rotating corrections depend on the microscopic coupling Hamiltonian and on how bare frequencies and couplings are calibrated. The scale $g^2/\omega_0=rJ^2/(4\omega_0)$ in E1 is not itself an EP displacement: such a displacement also depends on its matrix structure and on the control Jacobian. If an uncalibrated Hamiltonian correction has this scale and couples to the relevant control direction, comparison with an $O(J/r)$ memory displacement suggests the additional hierarchy $r^2J/\omega_0\ll1$, up to model-dependent coefficients. This is a scale comparison, not a universal numerical tolerance. Appendix~\ref{app:cr} analyzes one explicit coordinate-coupled auxiliary model and shows that its leading correction predominantly changes the required loss imbalance rather than the detuning. The EP must therefore be calibrated in both controls; no device-independent percentage follows from $g^2/\omega_0$ alone.'''+s[b:]
rep('These single-port estimates indicate that pole extraction requires extensive averaging and careful calibration; other ports or initial states may be more favorable.',r'''For this impulse-response shape, the retained tail contains only $0.17\%$ of the regular ring-down energy at $r=30$ and $5.65\%$ at $r=100$ over $0\le Jt\le4.8$; the prompt scattering term is excluded. The quoted tail SNR therefore does not compare total measurement resources across bandwidths. Local nonlinear least-squares simulations with 200 independent noise realizations per configuration give a relative RMS error of $9.5\%$ at $r=30$ and $10.5\%$ at $r=100$ for the joint fits at their predicted $10\%$ thresholds. These simulations use nearby calibrated initial guesses and do not establish global identifiability or robustness to drift and colored noise (Appendix~\ref{app:ringdown}). These single-port estimates indicate that pole extraction requires extensive averaging and careful calibration; other ports or initial states may be more favorable.''')
pos=s.index('\\subsection{Uniform response bound')
addition=r'''\subsection{Illustrative counter-rotating calibration}\label{app:cr}

To give the scale estimate in Sec.~\ref{sec:model} a definite meaning, consider the auxiliary interaction $\sum_{j=1}^2g_j(a_j+a_j\dg)(c+c\dg)$, retain the number-conserving direct system coupling $J$, and assume local Markov damping remains fixed. This is an illustrative microscopic model, not a characterization of either proposed device. In units of $J$, let $A=\omega_0\mathbb 1+A_r$ and let the real symmetric $3\times3$ matrix $C$ have only $C_{j3}=C_{3j}=g_j$. The doubled mean-amplitude generator is
\begin{equation}
 \mathcal A=\begin{pmatrix}A&C\\-C&-\bar A\end{pmatrix}.
\end{equation}
For a positive-frequency pole $z=\omega_0+O(J)$, eliminating the negative-frequency sector gives $A-C(z+\bar A)^{-1}C$. At fixed $r$ its expansion is
\begin{equation}
 A-\frac{C^2}{2\omega_0}
 +O\!\left(\frac{\|C\|^2(\|A_r\|+|z-\omega_0|)}{\omega_0^2}\right).
\end{equation}
In E1, with $g_1=g_2=g$, the system correction is $-g^2(\mathbb 1+\sigma_x)/(2\omega_0)$, while the auxiliary frequency shifts by $-g^2/\omega_0$. The system correction contains a common frequency shift and a change in coherent coupling, rather than a first-order differential detuning. For $r=100$ and $\omega_0/J=5000$, solving the EP condition of $\mathcal A$ changes the restored RWA controls by $(\delta d,\delta\eta)=(2.30\times10^{-5},-2.47\times10^{-3})$. These numbers are specific to this coupling and damping model. The discriminant error of the static approximation decreases by a factor close to four when $\omega_0$ doubles at fixed $r$, as expected for the displayed remainder. This doubled model is used only to test mean-amplitude calibration, not to extend the passive-scattering QFI result to counter-rotating dynamics.

\subsection{Local statistical validation of pole extraction}\label{app:ringdown}

We generate the port-1 regular impulse response from the full three-mode matrix at the nominal EP and retain $40/r\le Jt\le4.8$. The two-pole form stated in Sec.~\ref{sec:platforms} is fitted on this window. Its basis functions are entire in $\Delta$; at $\Delta=0$, $\cos(\sqrt\Delta t/2)=1$ and $\sin(\sqrt\Delta t/2)/(\sqrt\Delta/2)=t$. Power series implement these limits without division by zero. Analytic derivatives and a singular-value decomposition of the real design matrix determine the local Fisher bound without explicitly inverting its Gram matrix.

For the Monte Carlo check we use 801 equally spaced samples and independent circular complex noise with sample variance $N/\delta t$, where $\delta t$ is the sample interval. This is a discretized white-noise experiment. We initialize $\Delta$ at $0.9$ of its true value; for the joint fit we additionally offset $\bar z$ by $(0.002-0.002i)J$ and multiply the fitted complex amplitudes by $1.001$. Thus this is a local calibration test. A damped Gauss--Newton fit estimates either the two real components of $\Delta$ or all eight real parameters. We run 200 realizations for each of $r=30,100$, the two nuisance-parameter settings, and SNR factors $1,10$ relative to the local $10\%$ bound, using seed 20261129. All 1600 fits converge under the stated stopping rule. Their mean-square errors divided by the corresponding Fisher bounds range from $0.88$ to $1.14$; this finite-sample agreement does not prove exact efficiency or attainability under systematic noise. Increasing SNR by ten gives relative RMS errors of approximately $3\%$. These tests validate the local statistical calculation under its assumed noise model, not a total incident-photon budget.

'''
s=s[:pos]+addition+s[pos:]
rep('counter-rotating corrections beyond the static estimate above','counter-rotating effects beyond the illustrative fixed-damping model of Appendix~\\ref{app:cr}')
rep('The extensions in Sec.~\\ref{sec:model} and Sec.~\\ref{sec:sensing} were checked against the full model:', 'Five additional regression tests check the exact-EP limits, analytic derivatives, noiseless fitting, and the counter-rotating expansion; the local Monte Carlo and calibration calculations are described in Appendixes~\\ref{app:ringdown} and \\ref{app:cr}. The extensions in Sec.~\\ref{sec:model} and Sec.~\\ref{sec:sensing} were checked against the full model:')
p.write_text(s)
