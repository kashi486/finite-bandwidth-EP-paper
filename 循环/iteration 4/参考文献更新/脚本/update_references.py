from pathlib import Path
import re
p=Path('work/reference-update/paper.tex');s=p.read_text()
def rep(a,b):
 global s
 assert s.count(a)==1,(a[:70],s.count(a));s=s.replace(a,b)
rep('To separate amplitude damping from phase noise, consider the explicit RWA master equation', 'The coherently driven dissipative Kerr cavity is a standard quantum-optical model of nonlinear response~\\cite{DrummondWalls1980}. To separate amplitude damping from phase noise, consider the explicit RWA master equation')
rep('Finally, a constant $\\Phi$ is a white-noise assumption. For a free mode', 'Finally, a constant $\\Phi$ is a white-noise assumption. Random-frequency modulation and its spectral consequences are described by stochastic line-shape theory~\\cite{Kubo1969}. For a free mode')
rep('\\textit{Two standard facts.} (a)', '\\textit{Two standard facts.} We use the Gaussian-state QFI formulas derived from Gaussian fidelity~\\cite{Banchi2015}. (a)')
rep('For a Gaussian state the QFI is the sum of a covariance term', 'For a Gaussian state~\\cite{Banchi2015}, the QFI is the sum of a covariance term')
p.write_text(s)
p=Path('work/reference-update/refs.bib');s=p.read_text();a=s.index('@misc{Ali2026,');b=s.index('\n@misc{Chen2026,',a);s=s[:a]+s[b:]
for k in ['Banchi2015','DrummondWalls1980','Kubo1969']:assert k not in s
s+=r'''
@article{Banchi2015,
  author = {Banchi, Leonardo and Braunstein, Samuel L. and Pirandola, Stefano},
  title = {Quantum fidelity for arbitrary {G}aussian states},
  journal = {Phys. Rev. Lett.}, volume = {115}, pages = {260501}, year = {2015},
  doi = {10.1103/PhysRevLett.115.260501}}

@article{DrummondWalls1980,
  author = {Drummond, P. D. and Walls, D. F.},
  title = {Quantum theory of optical bistability. {I}. {N}onlinear polarisability model},
  journal = {J. Phys. A: Math. Gen.}, volume = {13}, pages = {725--741}, year = {1980},
  doi = {10.1088/0305-4470/13/2/034}}

@incollection{Kubo1969,
  author = {Kubo, Ryogo},
  title = {A stochastic theory of line shape},
  booktitle = {Stochastic Processes in Chemical Physics},
  series = {Advances in Chemical Physics}, volume = {15},
  editor = {Shuler, K. E.}, publisher = {Wiley}, year = {1969},
  doi = {10.1002/9780470143605.ch6}}
'''
p.write_text(s)
