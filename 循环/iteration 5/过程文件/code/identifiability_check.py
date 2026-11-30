"""Numerical regression for the exactly isospectral E3 memory pair.
The determinant identity in the manuscript is the proof; these samples are checks.
"""
import json
from pathlib import Path
import numpy as np
from fbep import zero_contraction, Model


def check():
    m=zero_contraction()
    # Swap normalized mode directions while keeping each linewidth's coupling magnitude.
    V=m.V[:,::-1]*np.sqrt(m.rho/m.rho[::-1])
    alt=Model(m.B,V,m.rho)
    sy=np.array([[0,-1j],[1j,0]])
    np.testing.assert_allclose(m.S,alt.S,atol=1e-14)
    np.testing.assert_allclose(m.T,.75*np.eye(2)+.25*sy,atol=1e-14)
    np.testing.assert_allclose(alt.T,.75*np.eye(2)-.25*sy,atol=1e-14)
    np.testing.assert_allclose(m.N@sy+sy@m.N,0,atol=1e-14)
    errs=[]
    for r in [30,100,1000]:
        for z in [0.,1+1j,-.3-2j]:
            a=np.linalg.det(z*np.eye(4)-m.full(r));b=np.linalg.det(z*np.eye(4)-alt.full(r))
            errs.append(float(abs(a-b)/max(1,abs(a))))
    assert max(errs)<1e-12
    return {'same_S':True,'different_T_norm':float(np.linalg.norm(m.T-alt.T)),
        'max_relative_full_determinant_difference':max(errs),
        'identity':'det(zI-B-Sigma)=(z+2i-a(z))^2-b(z)^2, invariant under b -> -b'}

if __name__=='__main__':
    result=check();print(json.dumps(result,indent=2))
    (Path(__file__).resolve().parent.parent/'results/identifiability_check.json').write_text(json.dumps(result,indent=2))
