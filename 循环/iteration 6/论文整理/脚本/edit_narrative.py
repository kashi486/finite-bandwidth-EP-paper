from pathlib import Path
import shutil,hashlib,json,re
src=Path('/Users/kashi/finite-bandwidth-EP-paper');dst=Path('work/editorial');dst.mkdir(exist_ok=False)
for name in ['paper.tex','paper.pdf','paper.bbl','refs.bib','README.md','requirements.txt']:
 shutil.copy2(src/name,dst/name)
for name in ['code','results','figures']:
 shutil.copytree(src/name,dst/name,ignore=shutil.ignore_patterns('__pycache__','.mpl'))
(dst/'baseline-sha256.json').write_text(json.dumps({n:hashlib.sha256((src/n).read_bytes()).hexdigest() for n in ['paper.tex','paper.pdf','paper.bbl','refs.bib','README.md']},indent=2))
s=(dst/'paper.tex').read_text();old=s
# Split appendices into coherent groups, retaining each existing subsection verbatim.
main,app=s.split('\\appendix\n',1)
num=app[app.index('\\section{Numerical methods}'):]
appbody=app[app.index('\\subsection{An identity'):app.index('\\section{Numerical methods}')]
parts=re.split(r'(?=\\subsection\{)',appbody);parts=[p for p in parts if p.strip()]
def part(prefix):return next(p for p in parts if p.startswith('\\subsection{'+prefix))
algebra=[part('An identity'),part('Coefficients')]
bounds=[part('Uniform response'),part('Resolvent bound'),part('Proof of Proposition')]
physical=[part('Illustrative counter'),part('Kerr response'),part('Finite-time quantum')]
readout=[part('Local statistical'),part('Calibration error'),part('Parameterized drift')]
# Model extensions are retained in appendices; the core model states their scope briefly.
a=main.index('\\textit{Validity of');b=main.index('\\textit{Detuned auxiliary');c=main.index('\\textit{Running example')
validity=main[a:b];detuned=main[b:c]
validity=validity.replace('\\textit{Validity of the large-bandwidth limit.}---','\\subsection{Validity of the bandwidth limit}\\label{app:validity}\n\n',1)
detuned=detuned.replace('\\textit{Detuned auxiliary modes.}---','\\subsection{Detuned auxiliary modes}\\label{app:detuned}\n\n',1)
main=main[:a]+r'''The model assumes linear amplitude damping and the rotating-wave approximation (RWA). Its physical bandwidth window is $J\ll\kappa_a\ll\omega_0$, with $g\ll\omega_0$. Counter-rotating calibration and auxiliary detunings are treated in Appendixes~\ref{app:validity}, \ref{app:cr} and \ref{app:detuned}. Their additional assumptions are kept separate from the real-$P$ model used in the main theorem.

'''+main[c:]
# Extended response bounds and examples stay together with their proofs.
a=main.index('The assumption $d_{\\min}>0$ can be relaxed.');b=main.index('\\subsection{Responsivity',a)
response_extension=main[a:b]
main=main[:a]+r'''Strictly positive local damping is sufficient, but not necessary. Appendix~\ref{app:responseextensions} extends the bound to $D+S\succ0$ and, more generally, to models with a certified finite Markovian resolvent bound [Eq.~\eqref{eq:resolventbound}]. This includes singular loss matrices without real-axis dark modes; projected observables require a separate treatment when a dark mode is present.

'''+main[b:]
# Unequal-temperature details belong with the corresponding information proof.
a=main.index('\\textit{Unequal channel temperatures.}');b=main.index('For E1 with the probe on mode 1',a)
temperatures=main[a:b].replace('\\textit{Unequal channel temperatures.}---','\\subsection{Unequal channel temperatures}\\label{app:temperatures}\n\n',1)
main=main[:a]+r'''For unequal channel temperatures, Eq.~\eqref{eq:fdisp} gives the displacement contribution to the QFI. The covariance contribution and the restrictions on probe power are discussed in Appendix~\ref{app:temperatures}; the full thermal-output QFI is not given by this displacement term alone.

'''+main[b:]
# All detailed finite-time results and their table are preserved alongside the methods.
a=main.index('\\subsection{Finite-time output states with');b=main.index('\\section{Parameter requirements',a)
finite=main[a:b].replace('\\subsection{Finite-time output states with physical corrections}','\\subsection{Finite-time protocol and output information}\\label{app:outputprotocol}',1)
main=main[:a]+r'''\subsection{Scope beyond the linear RWA model}
Kerr terms, phase noise and counter-rotating couplings require the output state rather than its mean response alone. Appendixes~\ref{app:nonlinear}, \ref{app:outputprotocol} and \ref{app:outputqfi} give explicit model checks and finite-time calculations, including detection loss and unobserved phase environments. A parameter-independent initial state and bath coupling give the bound in Eq.~\eqref{eq:finiteqfibound}: finite integrated second moments exclude a QFI divergence at fixed observation time. The numerical tests cover white phase noise and specified Gaussian OU frequency noise. They do not establish the bandwidth-uniform steady-state rate bound for these extensions or the attainability of their non-Gaussian output QFI by homodyne detection.

%======================================================================
'''+main[b:]
# Retain implementation numbers, fit windows, budgets and assumptions in one appendix.
a=main.index('\\section{Parameter requirements');b=main.index('\\section{Conclusion}',a)
platform=main[a:b];body=platform[platform.index('\n',platform.index('\\label{sec:platforms}'))+1:]
main=main[:a]+r'''\section{Implementation and calibration}\label{sec:platforms}

For E1, the auxiliary linewidth and coupling satisfy $\kappa_a=rJ$ and $g=\sqrt{J\kappa_a}/2$. The local energy decay rates are $6J$ and $2J$. A proposed microwave configuration with $J/2\pi=1$ MHz and $\kappa_a/2\pi=100$ MHz therefore requires couplings $g_{1,2}/2\pi=5$ MHz. At $r=100$, the exact pole splitting is about $2\pi\times0.50$ MHz and the restored-EP detuning shift is $2\pi\times53$ kHz. These scales motivate an implementation study; they do not establish resolved spectral peaks or an experimentally realized three-mode device. Appendix~\ref{app:implementation} gives the platform comparison, exact-versus-asymptotic values and required calibration checks.

A measured splitting must also be distinguished from control drift. In E1, a detuning error $d+1=5/r$ reproduces the leading memory contribution to the squared splitting. Extracting that contribution therefore requires independent calibration or additional observables. Interleaved complex spectra at $\omega/J=-2,0,2$ supply such information because the zero-frequency self-energy is independent of bandwidth at fixed $S$. The ring-down analysis and parameterized drift tests are given in Appendixes~\ref{app:ringdown}, \ref{app:calibration} and \ref{app:drift}. Their noise assumptions and photon budgets are explicit; no measured device drift spectrum is supplied.

%======================================================================
'''+main[b:]
# Move the E3 nonuniqueness derivation out of the example, keeping its conclusion visible.
a=main.index('Pole positions also need not identify the full memory matrix.');b=main.index('\n\n',a)
isospectral=main[a:b]
main=main[:a]+r'''The isospectral construction in Appendix~\ref{app:isospectral} also shows that pole positions alone need not determine the full memory matrix.'''+main[b:]
# Abstract and introduction emphasize the result and its logical route.
a=main.index('\\begin{abstract}');b=main.index('\\end{abstract}',a)
main=main[:a]+r'''\begin{abstract}
Finite reservoir bandwidth perturbs exceptional points (EPs) designed with Markovian effective generators. For passive two-mode systems coupled to Lorentzian reservoirs, we derive an exact analytic slow generator and show that its squared pole splitting is $(z_+-z_-)^2=4\eps z_0\tr(NT)+\Delta_2\eps^2+O(\eps^3)$, where $\eps=1/r$, $z_0$ is the Markovian EP eigenvalue, $N$ is its nilpotent part, and $\eps T$ is the first time moment of the memory kernel. We give $\Delta_2$ in closed form. The contraction $\tr(NT)$ determines whether the leading splitting scales as $r^{-1/2}$; when it vanishes, the splitting is $O(r^{-1})$. For a specified single correlation time, this contraction is fixed by the Markovian generator and reservoir-induced loss matrix $S$. Unequal memory times can distinguish reservoirs with the same values of both. We obtain the local crossover, symmetry-protected finite-bandwidth EPs and the control shift that restores an EP. Despite the square-root pole splitting, the real-frequency response and the QFI rate for a Hamiltonian parameter change only at $O(r^{-1})$ under a uniform finite resolvent bound, for a coherent probe and vacuum or equal-occupation thermal inputs. Model corrections and calibration requirements delimit these sensing conclusions.
'''+main[b:]
a=main.index('We apply invariant-subspace adiabatic elimination');b=main.index('%======================================================================',a)
main=main[:a]+r'''We use invariant-subspace adiabatic elimination~\cite{Egusquiza2013,Sanz2015} to identify the reservoir perturbation of the slow generator, then apply Jordan-block perturbation theory~\cite{Lidskii1966,Moro1997,Kato}. These established methods lead to the reservoir-specific contraction $\tr(NT)$, its second-order correction $\Delta_2$ and a recursion for higher orders. The criterion separates reservoirs with identical Markovian data and determines the crossover and EP-restoration conditions. A separate real-frequency analysis shows why square-root pole splitting does not imply a square-root change in statistical sensitivity.

Sections~\ref{sec:model} and \ref{sec:criterion} define the model and derive the criterion. Sections~\ref{sec:examples}--\ref{sec:restore} give examples, the crossover and EP restoration. Section~\ref{sec:sensing} treats response and sensing, and Sec.~\ref{sec:platforms} states the implementation requirements. The appendices separate analytical proofs, physical corrections, output-state calculations and calibration tests.

'''+main[b:]
# Explain why the analytic matrix, not individual eigenvectors, is the calculation object.
needle='\\subsection{Exact slow reduction}'
main=main.replace(needle,r'''The derivation separates two steps. We first reduce the full model to an analytic matrix whose eigenvalues are exactly the slow poles. We then expand its discriminant, which remains analytic when the individual eigenvalues have square-root branches.

'''+needle,1)
main=re.sub(r'\\textit\{Step \d: [^}]*\} ', '', main)
main=main.replace('Three remarks are in order. First,','The contraction has three useful properties.').replace('Second, the leading reservoir correction','The leading reservoir correction').replace('Third, part (i)','Part (i)')
main=main.replace('\\emph{exactly}','exactly')
for name in ['Running example.','E1: common pseudomode.','E2: independent baths with unequal memory.','E3: zero contraction.']:
 main=main.replace('\\textit{'+name+'}---',name+' ')
# A concise conclusion states the main result, its consequence, and its boundary.
a=main.index('\\section{Conclusion}');b=main.index('\\begin{acknowledgments}',a)
main=main[:a]+r'''\section{Conclusion}\label{sec:conclusion}

For passive Lorentzian embeddings near a second-order EP, the leading bandwidth perturbation is $TA_0$. Its projection onto the nilpotent part of the Markovian generator, $\tr(NT)$, determines whether the pole splitting begins at $r^{-1/2}$ or at order $r^{-1}$ or smaller. The coefficient $\Delta_2$ resolves the zero-contraction case and the local crossover. A single specified correlation time fixes $T$ through $S$, whereas unequal memory times add information beyond the Markovian generator and reservoir-induced loss. The isospectral example limits what can be reconstructed from pole positions alone.

Two transverse real controls restore the EP with an $O(r^{-1})$ shift, after which the square-root response to a control perturbation survives. For the stated linear probe and noise model, a uniform resolvent bound instead gives $O(r^{-1})$ changes in the measured response and Hamiltonian-parameter QFI rate. The eigenvalue singularity therefore does not produce a divergent statistical sensitivity in this setting.

The appendices treat detunings, singular loss matrices, unequal-temperature displacement information, counter-rotating and Kerr corrections, phase noise and finite-time output states. They also quantify the distinction between readout noise and calibration uncertainty. These extensions retain their own assumptions; the general nonlinear steady-state rate bound, dressed device dissipation, more general noise spectra, higher-order EPs, divergent memory moments, active or nonreciprocal systems and nonclassical probes remain outside the analysis. The implementation scales and drift models require experimental calibration. Related adiabatic elimination near waveguide EPs is discussed in Ref.~\cite{Sharaf2018}.

'''+main[b:]
# Group appendices by their role in the argument.
appnew='\\appendix\n\n\\section{Analytical proofs and extensions}\\label{app:proofs}\n\n'+''.join(algebra)+detuned+'\n\\subsection{Spectral nonuniqueness of the memory matrix}\\label{app:isospectral}\n\n'+isospectral+'\n\n'+''.join(bounds)+'\n\\subsection{Response bounds with singular local loss}\\label{app:responseextensions}\n\n'+response_extension+temperatures
appnew+='\n\\section{Physical corrections and output-state validation}\\label{app:physical}\n\n'+validity+''.join(physical[:2])+finite+physical[2]
appnew+='\n\\section{Readout, calibration and implementation}\\label{app:readout}\n\n'+''.join(readout)+'\n\\subsection{Implementation scales and measurement budgets}\\label{app:implementation}\n\n'+body
appnew+='\n'+num
s=main+appnew
# Structural fidelity: every original display equation, label and citation survives.
def displays(t):return sorted(re.findall(r'\\begin\{(equation\*?)\}([\s\S]*?)\\end\{\1\}',t))
assert displays(old)==displays(s),'Display equation changed or lost'
for pat in [r'\\label\{([^}]+)\}',r'\\cite\{([^}]+)\}']:
 assert set(re.findall(pat,old))<=set(re.findall(pat,s)),pat
(dst/'paper.tex').write_text(s)
print('Prepared editorial revision; all original display equations, citation commands and labels retained.')
