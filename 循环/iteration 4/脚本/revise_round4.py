from pathlib import Path
p=Path('work/iteration-04/paper.tex');s=p.read_text()
def rep(a,b):
 global s
 assert s.count(a)==1,(a[:75],s.count(a));s=s.replace(a,b)
rep('White pure dephasing adds to $D$ at the level of the mean amplitudes, so the pole and response statements also apply with this effective $D$; Kerr nonlinearities are neglected, which requires weak driving.', r'''For independent white pure dephasing on the system modes, the first-moment equations close with $D$ replaced by $D+\Phi$, where $\Phi=\mathrm{diag}(\gamma_{\phi,j})$ is defined by the jumps $\sqrt{2\gamma_{\phi,j}}\,a_j\dg a_j$. The amplitude-pole criterion then applies to the recalibrated generator, while the coherent-output QFI formula does not follow from this replacement. Kerr terms are absent from Eq.~\eqref{eq:model}. Their effect vanishes in vacuum linear response but can persist at finite thermal occupation even as the probe tends to zero; weak driving alone is not a general validity condition. Appendix~\ref{app:nonlinear} specifies the extended master equation and quantifies these distinctions.''')
rep('Here $D$ must consist of linear amplitude damping only: pure dephasing produces the same mean-amplitude decay but a different, non-Gaussian quantum noise, and is excluded from Proposition~\\ref{prop:noise}.', r'''Here $D$ must consist of linear amplitude damping only. Pure dephasing can reproduce an added first-moment decay without preserving coherent output states, and is excluded from Proposition~\ref{prop:noise}. The Kerr and phase-noise checks in Appendix~\ref{app:nonlinear} concern mean response and do not establish a QFI bound for those extensions.''')
rep('which is negligible per probe photon at strong probing.', 'which becomes small per probe photon as the flux increases within the linear model. This flux limit cannot be applied to a Kerr device without checking its occupation-dependent response; averaging at fixed low occupation avoids that additional extrapolation.')
# Give the model's validity a visible experimental calibration prescription.
needle='The measured linewidth of a refrigerator-damped resonator may include dephasing~\\cite{Partanen2019}, so its energy decay rate must be calibrated separately.'
rep(needle,needle+r''' For the proposed test, one must also characterize the system-mode phase-noise rates, Kerr coefficients, and background occupation. Spectra should be compared across probe powers and extrapolated to the vacuum linear-response regime where accessible. A small power shift relative to the linewidth alone is insufficient to certify the much smaller memory-induced discriminant; its power dependence must be below the target splitting error. Accumulating signal by repeated low-occupation measurements is compatible with this check, whereas increasing instantaneous probe power can change the model being tested.''')
# Add a uniform bound to the previously illustrative counter-rotating calculation.
needle='This doubled model is used only to test mean-amplitude calibration, not to extend the passive-scattering QFI result to counter-rotating dynamics.'
rep(needle,needle+r'''

There is also a quantitative remainder bound within this specified model. Let $z=\omega_0+\omega$, $|\omega|\le Z$, $a=Z+\|A_r\|_2<2\omega_0$, and $A_{\rm stat}=A_r-C^2/(2\omega_0)$. The exact positive-frequency generator differs from the static one by
\begin{equation}
 E(z)=-C(z+\bar A)^{-1}C+\frac{C^2}{2\omega_0},\qquad
 \|E(z)\|_2\le\eta_{\rm cr}\equiv
 \frac{\|C\|_2^2a}{2\omega_0(2\omega_0-a)}.
 \label{eq:crbound}
\end{equation}
This follows from the Neumann bound for $(2\omega_0\mathbb 1+\omega\mathbb 1+\bar A_r)^{-1}$. If the amplitude-loss matrix of $A_{\rm stat}$ is bounded below by $d_*\mathbb 1$ and $\eta_{\rm cr}<d_*$, the resolvent identity gives the band-uniform positive-frequency response bound $\|\chi_{\rm cr}-\chi_{\rm stat}\|_2\le\eta_{\rm cr}/[d_*(d_*-\eta_{\rm cr})]$. This comparison includes calibration of the whole static frequency and coupling matrix, not just an EP-control adjustment. For E1, $r=100$, $\omega_0/J=5000$, $Z/J=10$ and $d_*/J=1$, $\eta_{\rm cr}/J=3.07\times10^{-5}$; a 201-point band scan gives a largest response difference $4.37\times10^{-6}/J$, below the analytic bound $3.07\times10^{-5}/J$. The scan checks the bound numerically; it does not establish the supremum independently. Repeating the calculation at $r=30,300$ also satisfies the bound and yields stable doubled matrices.

These statements condition on fixed local Markov damping. Outside the RWA, deriving the jump operators and noise spectra in a dressed rather than bare basis is a separate physical step~\cite{Beaudoin2011}. The bound does not control errors in that dissipator or certify a non-RWA quantum-output noise model.

\subsection{Kerr response and phase noise}\label{app:nonlinear}

To separate amplitude damping from phase noise, consider the explicit RWA master equation
\begin{equation}
\begin{aligned}
 \dot\rho={}&-i[H_{\rm quad}+H_K+H_f,\rho]
 +\sum_j2D_{jj}\mathcal D[\hat a_j]\rho\\
 &+\sum_\ell r\rho_\ell\mathcal D[\hat c_\ell]\rho
 +\sum_j2\gamma_{\phi,j}\mathcal D[\hat n_j]\rho,
\end{aligned}
 \label{eq:extendedmaster}
\end{equation}
where $\mathcal D[L]\rho=L\rho L\dg-\{L\dg L,\rho\}/2$, $\hat n_j=\hat a_j\dg\hat a_j$, $H_K=\sum_jK_j\hat n_j(\hat n_j-1)/2$, and $H_f=i(f\hat a_p\dg-f^*\hat a_p)$. The quadratic Hamiltonian $H_{\rm quad}$ contains $h$ and the system--auxiliary couplings of Eq.~\eqref{eq:model}. Equation~\eqref{eq:extendedmaster} assumes vacuum amplitude-loss channels; thermal channels are added explicitly in the single-mode check below. For $\alpha_j=\langle\hat a_j\rangle$ its exact first-moment equation is
\begin{equation}
 i\dot{\boldsymbol\alpha}
 =[h-i(D+\Phi)]\boldsymbol\alpha+\sqrt r\,V\langle\hat c\rangle
 +\boldsymbol k+if e_p,\qquad
 k_j=K_j\langle\hat a_j\dg\hat a_j\hat a_j\rangle.
 \label{eq:kerrmean}
\end{equation}
With $K_j=0$, white phase noise therefore changes the amplitude generator through $D+\Phi$ exactly, not through an additional energy-loss channel. For example, the Markov EP of E1 moves from $\eta=1$ to $\eta=1-(\gamma_{\phi,1}-\gamma_{\phi,2})/2$, with $d=-1$ unchanged; finite-bandwidth restoration must then use the new generator. This does not identify its amplitude EP with a Liouvillian EP.

When $K_j\neq0$, Eq.~\eqref{eq:kerrmean} generally does not close. For vacuum reservoirs and an infinitesimal coherent probe, the linear susceptibility samples vacuum--one-excitation coherences, on which $H_K$ vanishes exactly. The linear-response amplitude poles thus retain the quadratic result, including calibrated white dephasing. At finite occupation, a separate mean-field factorization $k_j\simeq K_j|\alpha_j|^2\alpha_j$ gives a tangent equation containing both $2K_j|\alpha_j|^2\delta\alpha_j$ and $K_j\alpha_j^2\delta\alpha_j^*$. Its doubled tangent matrix is not the passive generator used in Theorem~\ref{thm:unfold}, and this factorization is not a general quantum justification. For generic matrix directions with system scales of order $J$, an uncalibrated shift of order $|K_j|n_j$ can mask an $O(J^2/r)$ squared splitting even if it is small compared with the linewidth. The scale $|K_j|n_j/J\ll r^{-1}$, or $\ll r^{-2}$ when a nonzero second-order discriminant leads, is an error-budget guide rather than a sufficient theorem for nonlinear sensing.

We check finite-occupation effects by solving Eq.~\eqref{eq:extendedmaster} in a truncated total-excitation Fock space, without mean-field factorization. At the nominal E1 controls with $r=30$, $K_1=K_2=J$ and no phase noise, the relative error of the steady amplitude vector against the quadratic prediction is $2.07\times10^{-5}$, $2.30\times10^{-4}$ and $2.07\times10^{-3}$ for $f/J=0.03,0.1,0.3$, consistent with a correction quadratic in the drive. With $(\gamma_{\phi,1},\gamma_{\phi,2})/J=(0.1,0.2)$, comparison with the appropriately dephased quadratic model gives $1.86\times10^{-5}$, $2.07\times10^{-4}$ and $1.86\times10^{-3}$. These checks use the nominal controls, not a claim of a restored nonlinear EP. Raising the total-excitation cutoff from three to four at the strongest drive changes the amplitude vector by less than $6\times10^{-7}$ relative; positivity, trace and stationary residuals are checked. Agreement at this one probe frequency is not a validation of nonlinear pole locations or QFI.

Weak probing does not remove a populated thermal Kerr background. A single resonant mode with $K/J=1$, amplitude damping $\kappa/J=1$, thermal occupation $n_{\rm th}=0.2$ and jumps $\sqrt{2\kappa(n_{\rm th}+1)}\,\hat a$, $\sqrt{2\kappa n_{\rm th}}\,\hat a\dg$ has $\alpha/f\simeq(0.819762-0.248234i)/J$ at $f/J=10^{-3}$ and $5\times10^{-4}$, whereas its quadratic value is $1/J$. The difference remains about $31\%$ in complex-response norm. Increasing its Fock cutoff from 14 to 18 changes this susceptibility by less than $4\times10^{-12}/J$. Background occupation and Kerr shifts must therefore be calibrated even in a weak-probe experiment.

Phase noise also changes the state statistics independently of the first moments. For a single resonant linear mode with amplitude damping $\kappa$, phase rate $\gamma_\phi$, vacuum loss input and drive $f$, Eq.~\eqref{eq:extendedmaster} gives
\begin{equation}
 \alpha=\frac{f}{\kappa+\gamma_\phi},\qquad
 \langle n\rangle=\frac{|f|^2}{\kappa(\kappa+\gamma_\phi)},\qquad
 \frac{\langle n\rangle-|\alpha|^2}{|\alpha|^2}
 =\frac{\gamma_\phi}{\kappa}.
 \label{eq:phaseincoherent}
\end{equation}
At $f/J=0.2$, $\kappa/J=1$, $\gamma_\phi/J=0.3$, the master equation yields $\alpha=0.153846$, $\langle n\rangle=0.0307692$ and an incoherent population $0.00710059$. Replacing phase noise by amplitude loss would reproduce $\alpha$ but incorrectly predict a coherent state. Equation~\eqref{eq:phaseincoherent} quantifies a state-moment difference, not a QFI correction; computing sensing precision with phase noise requires the actual output correlations or state.

Finally, a constant $\Phi$ is a white-noise assumption. For a free mode with stationary Gaussian frequency noise of covariance $(\gamma_\phi/\tau_\phi)e^{-|t|/\tau_\phi}$, averaging the random phase gives
\begin{equation}
 \langle a(t)\rangle=a(0)
 e^{-\kappa t-\gamma_\phi[t-\tau_\phi(1-e^{-t/\tau_\phi})]},
 \label{eq:coloredphase}
\end{equation}
which approaches $a(0)e^{-(\kappa+\gamma_\phi)t}$ as $\tau_\phi\to0$. Its relative difference from that white model is bounded by $e^{\gamma_\phi\tau_\phi}-1$. This scalar commuting-noise example identifies the role of the correlation time; it is not a bound for independently fluctuating frequencies in the coupled device. Such colored noise can require a different memory model and is outside the amplitude and QFI theorems proved here.''')
# Update the limitations to reflect the new, restricted studies.
rep('We have not treated higher-order EPs, reservoirs with power-law memory and a divergent first moment, counter-rotating effects beyond the illustrative fixed-damping model of Appendix~\\ref{app:cr}, non-white dephasing and Kerr nonlinearities, active or nonreciprocal sensors, or nonclassical probes,', r'''Appendixes~\ref{app:cr} and \ref{app:nonlinear} bound the residual counter-rotating response in a fixed-damping model, establish the white-dephasing first-moment replacement, and test Kerr mean response with explicit occupation and cutoff checks. These results do not extend the QFI theorem to Kerr or dephasing noise. We have not treated higher-order EPs, reservoirs with a divergent first memory moment, device-specific dressed dissipation beyond the RWA, general colored phase noise in a coupled system, nonlinear quantum sensing, active or nonreciprocal sensors, or nonclassical probes,''')
rep('Five additional regression tests check the exact-EP limits, analytic derivatives, noiseless fitting, and the counter-rotating expansion;', 'Five additional regression tests check the exact-EP limits, analytic derivatives, noiseless fitting, and the counter-rotating expansion; five further tests check the physical-correction models in Appendixes~\\ref{app:cr} and \\ref{app:nonlinear};')
# Remove a punctuation artifact left in the previous iteration.
rep('and hence analytic in $\\Delta$, ($\\Delta=', 'and hence analytic in $\\Delta$ ($\\Delta=')
p.write_text(s)
p=Path('work/iteration-04/refs.bib');s=p.read_text();assert 'Beaudoin2011' not in s
s+=r'''
@article{Beaudoin2011,
  author = {Beaudoin, F{\'e}lix and Gambetta, Jay M. and Blais, A.},
  title = {Dissipation and ultrastrong coupling in circuit {QED}},
  journal = {Phys. Rev. A}, volume = {84}, pages = {043832}, year = {2011},
  doi = {10.1103/PhysRevA.84.043832}}
'''
p.write_text(s)
