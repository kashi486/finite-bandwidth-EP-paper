from pathlib import Path
p=Path('work/iteration-05/paper.tex');s=p.read_text()
def replace(a,b):
 global s
 assert s.count(a)==1,(a[:90],s.count(a))
 s=s.replace(a,b)
replace('uniformly in frequency under a fixed positive damping bound,','uniformly in frequency under a fixed finite Markovian resolvent bound,')
a='When $D+S$ is singular without such a mode, $\\chi_\\infty$ is bounded but our explicit constant does not apply.'
b=r'''When $D+S$ is singular without such a mode, a resolvent estimate supplies a bound even though Eq.~\eqref{eq:respbound} does not apply directly. Let
\begin{equation}
\begin{aligned}
 M&\ge\sup_{\omega\in\mathbb R}\|\chi_\infty(\omega)\|_2,\qquad M<\infty,\\
 a&=4\|V\|_2^2/\rho_{\min}^2,\qquad b=1+\|A_0\|_2M.
\end{aligned}
\end{equation}
For $r\ge r_M=2ab$, the following estimates hold:
\begin{equation}
\begin{aligned}
 \sup_\omega\|\chi_r\|_2&\le K_M=2M,\\
 \sup_\omega\|\chi_r-\chi_\infty\|_2&\le C_M/r,\qquad C_M=2abM.
\end{aligned}
 \label{eq:resolventbound}
\end{equation}
The constant $M$ must bound the full real axis; a finite-grid maximum alone does not certify it. For a fixed passive model, such an $M$ exists precisely when there is no real-axis dark mode. For example, $h=\sigma_x$, $D=\mathrm{diag}(1,0)$, $V=(1/\sqrt2,0)^T$ and $P=1$ give $S=\mathrm{diag}(1,0)$ and a Markovian EP at $-i$, although $D+S$ is singular. Here
\begin{equation}
 \|\chi_\infty(\omega)\|_2
 =\frac{\sqrt{\omega^2+2}+1}{\omega^2+1}
 \le1+\sqrt2.
\end{equation}
Thus $M=1+\sqrt2$ is certified analytically, $r_M\simeq27.31$ and $C_M\simeq65.94$ in units of $J$. Numerical checks at $r=30,100,300,1000$ satisfy Eq.~\eqref{eq:resolventbound}; the frequency grids test the bound, while its uniform validity follows from the proof in Appendix~\ref{app:proofs}.'''
replace(a,b)
needle='The Fisher information of any specific measurement does not exceed the corresponding QFI.'
replace(needle,needle+r'''
The same conclusions hold under Eq.~\eqref{eq:resolventbound} for $r\ge r_M$: in Eq.~\eqref{eq:fisherbound}, replace $C/d_{\min}^2$ by $C_MK_M^2$ and $C/d_{\min}^3$ by $C_MK_M^3$, and the absolute QFI bound becomes $16\kappa_p\|E\|^2|\alpha|^2K_M^3$. This extension retains the same probe, channel and noise assumptions. It requires a uniform $M$ in any parameter family for which a uniform statement is made; stability at each point alone does not give a parameter-independent bound.''')
# Clearly separate a conditional single-parameter QFI from an uncalibrated multiparameter inference problem.
needle='This statement concerns the estimation of $\\delta$; it does not imply that the bandwidth itself, or its $O(r^{-1})$ effects, cannot be detected with enough probe photons.'
replace(needle,needle+r''' It is a single-parameter bound with all other model parameters calibrated. If unknown drift is fitted as a nuisance parameter, the attainable information must be recomputed for that statistical model; the conditional QFI is not a calibration guarantee.''')
needle='These single-port estimates indicate that pole extraction requires extensive averaging and careful calibration; other ports or initial states may be more favorable.'
replace(needle,needle+r''' Averaging reduces the assumed white noise but does not by itself remove a residual calibration error. For E1, the squared splitting is, to leading order,
\begin{equation}
 \Delta=(-10-20i)/r+(-2-4i)u+(-8+4i)v+\cdots,
 \label{eq:calibrationleading}
\end{equation}
where $u=d+1$ and $v=\eta-1$ are control errors. The memory term is identical to a detuning error $u=5/r$ at this order. If $u,v$ have zero mean and covariance $\mathcal C_c$, their leading RMS contribution to $\Delta$, relative to the memory signal, is
\begin{equation}
 \frac{\sqrt{\mathbb E|\delta\Delta|^2}}{|\Delta_{\rm mem}|}
 =\frac r5\sqrt{\sigma_d^2+4\sigma_\eta^2}.
 \label{eq:calibrationrms}
\end{equation}
For a $10\%$ calibration-error budget at $r=100$, the leading single-error limits are $\sigma_d\lesssim0.005$ or $\sigma_\eta\lesssim0.0025$; the full-model local derivatives give $0.00536$ and $0.00268$. With $J/2\pi=1$~MHz, these correspond to approximately $5.4$~kHz of detuning uncertainty or $2.7$~kHz in the amplitude-loss imbalance parameter, each considered separately. These are required tolerances, not measured drift levels, and biases must be budgeted separately. A measurement of $\Delta$ alone cannot distinguish bandwidth from two unconstrained control drifts locally (Appendix~\ref{app:calibration}). Independent calibration or additional observables are therefore needed to attribute a measured splitting to memory.''')
# Existing proof section: new resolvent argument.
needle='\n\\subsection{Proof of Proposition~\\ref{prop:noise}}'
new=r'''
\subsection{Resolvent bound without a strictly positive loss matrix}

For a passive $A_0=h-i(D+S)$, a real eigenvalue $\omega$ requires an eigenvector $v$ with $(D+S)v=0$ and $hv=\omega v$: taking the imaginary part of $v\dg A_0v$ proves necessity, and substitution proves sufficiency. If there is no such mode, $\chi_\infty$ is continuous on the real axis and tends to zero at infinity, so its supremum is finite. The full passive matrix $A_r$ has no real eigenvalue either. Indeed, a real eigenvector would have zero auxiliary component because $P>0$, and its system component would satisfy $Dv=0$, $V\dg v=0$ and $hv=\omega v$, giving the same dark mode.

Let $E_r(\omega)=\Sigma_r(\omega)+iS$. Step 1 of the preceding proof gives $\|E_r(\omega)\|_2\le a|\omega|/r$, while $\omega\chi_\infty=\mathbb 1+A_0\chi_\infty$ gives $|\omega|\|\chi_\infty\|_2\le b$. Hence $\|E_r\chi_\infty\|_2\le ab/r$. The factorization
\begin{equation}
 \chi_r=\chi_\infty(\mathbb 1-E_r\chi_\infty)^{-1}
\end{equation}
and the Neumann estimate imply, whenever $ab/r<1$,
\begin{equation}
\begin{aligned}
 \|\chi_r\|_2&\le\frac{M}{1-ab/r},\\
 \|\chi_r-\chi_\infty\|_2&\le\frac{abM}{r(1-ab/r)}.
\end{aligned}
\end{equation}
For $r\ge2ab$ these are Eq.~\eqref{eq:resolventbound}. In the singular-loss example, inversion of the $2\times2$ matrix gives the stated norm, which decreases with $|\omega|$, and $\|A_0\|_2=1+\sqrt2$. The proof of Eq.~\eqref{eq:fisherbound} only uses a common response bound and a response-difference bound. Taking these to be $K_M$ and $C_M/r$ proves the extension stated after Proposition~\ref{prop:noise}. Neither constant is assumed uniform as a dark-mode limit is approached.
'''
replace(needle,new+needle)
# New calibration derivation next to statistical validation.
needle='\n\\subsection{Uniform response bound, Eq.~\\eqref{eq:respbound}}'
new=r'''
\subsection{Calibration error and local identifiability}\label{app:calibration}

The E1 expansion about the nominal controls follows from Eq.~\eqref{eq:qseries}:
\begin{equation}
\begin{aligned}
 \Delta={}&(-10-20i)\eps+(-2-4i)u+(-8+4i)v\\
 &+O\!\left(\eps^2+\eps\|(u,v)\|+\|(u,v)\|^2\right).
\end{aligned}
\end{equation}
The Jacobian of $(\operatorname{Re}\Delta,\operatorname{Im}\Delta)$ with respect to $(u,v)$ is
\begin{equation}
 J_c=\begin{pmatrix}-2&-8\\-4&4\end{pmatrix},\qquad
 J_c^TJ_c=\mathrm{diag}(20,80).
\end{equation}
For zero-mean errors with covariance $\mathcal C_c$, $\mathbb E|\delta\Delta|^2=\tr(J_c\mathcal C_cJ_c^T)$ at leading order. The orthogonality of the columns gives Eq.~\eqref{eq:calibrationrms}, including correlated control errors; it does not remove a nonzero mean error. At finite $r$, both the Jacobian and the reference memory signal must be taken from the full model if higher-order corrections matter.

The leading bandwidth column is $(-10,-20)^T=5J_c(1,0)^T$, so the three-parameter Jacobian for $(u,v,\eps)$ has a null direction $(-5,0,1)^T$. The ambiguity persists locally at finite large $r$. Since $\det J_c=-40\neq0$, the real implicit-function theorem gives compensating control changes that keep the complex $\Delta$ fixed while $\eps$ changes. Numerically, E1 at $(r,d,\eta)=(100,-1,1)$ and at $(110,-0.9946851762,1.0000407079)$ has the same squared slow-pole splitting to the displayed control precision; using the unrounded controls gives a residual below $5\times10^{-15}$ in the numerical calculation. This is a degeneracy of the squared-splitting observable, not a claim that the full spectra or pole centers coincide. A local Gaussian measurement of the two components of $\Delta$ with fixed covariance therefore has a rank-at-most-two Fisher matrix for these three parameters, and zero information for $\eps$ after projecting out two unconstrained control errors. Additional data, calibrated controls or a specified drift prior can remove this ambiguity.

More generally, Eq.~\eqref{eq:qadd} gives a deterministic error budget for a perturbation $\delta A$ of a $2\times2$ effective generator $A$. With $N_A=A-\tr(A)\mathbb 1/2$ and the Frobenius norm,
\begin{equation}
 |4q(A+\delta A)-4q(A)|
 \le4\|N_A\|_F\|\delta A\|_F+2\|\delta A\|_F^2.
\end{equation}
Here $|\tr(N_A\delta A)|\le\|N_A\|_F\|\delta A\|_F$ and $|q(\delta A)|\le\|\delta A\|_F^2/2$ follow from Cauchy--Schwarz and the traceless projection. The bound concerns the effective generator: an uncertainty in a raw device parameter must first be propagated through the reduction. It supplies a conservative calibration criterion but does not replace device-specific drift measurements.
'''
# Fix a literal slash missed in a raw multiline string before writing.
new=new.replace('\n\\end{aligned}', '\n\\end{aligned}')
replace(needle,new+needle)
replace('and a fixed positive damping bound,','and a fixed finite Markovian resolvent bound,')
replace('vanishing local loss as long as $D+S\\succ0$,','vanishing local loss, including singular $D+S$ when there is no real-axis dark mode [Eq.~\\eqref{eq:resolventbound}],')
needle='These results do not extend the QFI theorem to Kerr or dephasing noise.'
replace(needle,needle+' The calibration analysis also separates random readout noise from control uncertainty: an uncalibrated squared splitting alone does not identify memory in the presence of two free control drifts.')
needle='five further tests check the physical-correction models in Appendixes~\\ref{app:cr} and \\ref{app:nonlinear};'
replace(needle,needle+' five round-five tests check the singular-loss response and QFI bounds, exclusion of a dark mode, control-error propagation, local splitting ambiguity and a deterministic discriminant-error bound;')
needle='Not formalized are the existence and analyticity of $X(\\eps)$,'
replace(needle,'The new resolvent extension and calibration analysis are not included in those Lean proofs. Not formalized are the existence and analyticity of $X(\\eps)$,')
p.write_text(s)
print('Revised paper; added analytic response extension and calibration appendix.')
