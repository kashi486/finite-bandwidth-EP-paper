"""Independent deterministic checks using polynomials and divided differences."""
import csv
import json
from pathlib import Path
import numpy as np
from numpy.polynomial import Polynomial

from circuit import GAMMA, J, PROBE, design, gap, matrix, moments, poles, scatter, TONES

HERE = Path(__file__).resolve().parent


def four_tone(w, y):
    """One scalar diagonal from an assumed calibration, without a known rate scale."""
    first = np.diff(y)/np.diff(w)
    second = np.diff(first)/(w[2:]-w[:-2])
    d = (w[-1]*second[1]-w[0]*second[0])/(second[0]-second[1])
    residue = second[0]*np.prod(w[:3]+d)
    scale = 1-first[0]-residue/np.prod(w[:2]+d)
    return -residue/(scale*d*d), scale


def main():
    for u in [-1,0,1]:
        p = design(u)
        z = Polynomial([0,1])
        a,b,c,d = [z-v for v in np.diag(matrix(p))]
        determinant = (a*c-p[5]*p[7]/2)*(b*d-p[6]*p[8]/2)-J**2*c*d
        roots = determinant.roots()
        for root in poles(p):
            assert min(abs(root-roots)) < 1e-5
        if u == 0:
            small = (z+1j)*c-p[5]*p[7]/2
            np.testing.assert_allclose((small**2).coef,determinant.coef)
        # Artificial unequal rates and auxiliary detunings exercise the four-tone formulas.
        p[9:11] = [.1,-.25]
        freq = np.array([-5.,-1.5,1.5,5.])
        assumed = np.array([.97,1.025])
        inv = np.linalg.inv(1j*(scatter(freq,p)-np.eye(2)))
        y = freq[:,None]-PROBE*assumed*np.diagonal(inv,axis1=-2,axis2=-1)
        target = -p[5:7]*p[7:9]/2/(-p[9:11]+.5j*p[7:9])**2
        np.testing.assert_allclose(moments(scatter(TONES,p)),target,atol=2e-14)
        for j in range(2):
            m,s = four_tone(freq,y[:,j])
            np.testing.assert_allclose([m,s],[target[j],assumed[j]],atol=2e-11)
    # Recover the wide-band prediction in a regime well separated from the slow poles.
    p = design(1)
    p[7:9] *= 1000.
    leading = -4*J*(1+GAMMA)*2*GAMMA*(1/p[7]-1/p[8])
    np.testing.assert_allclose(gap(p),leading,rtol=.002,atol=1e-10)
    with (HERE/'pole_fit_trials.csv').open() as handle:
        trials = list(csv.DictReader(handle))
    with (HERE/'pole_fit.json').open() as handle:
        summary = json.load(handle)
    for s in ['A','B','control1','control2']:
        group = [r for r in trials if r['setting']==s]
        assert len(group) == 400
        assert sum(int(r['accepted']) for r in group) == summary[s]['accepted']
    print('Verified quartic roots, exact control factorization, three/four-tone inversion, wide-band limit and pole trial counts.')


if __name__ == '__main__':
    main()
