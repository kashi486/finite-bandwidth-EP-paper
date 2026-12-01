"""Independent deterministic checks using polynomials and divided differences."""
import csv
import json
from pathlib import Path
import numpy as np
from numpy.polynomial import Polynomial

from pole_estimator import fit
from pole_sweep import GRID, matched_moment_control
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
    for setting in {r['setting'] for r in trials}:
        group = [r for r in trials if r['setting'] == setting]
        assert len(group) == 400
        assert sum(int(r['accepted']) for r in group) == summary[setting]['accepted']
    pairs = [('exchange','A','B'), ('stationary','control1','control2'),
             ('loss','lossA','lossB'), ('long','longA','longB'),
             ('longStationary','longControl1','longControl2'), ('matched','matched1','matched2')]
    pairs += [(k,k+'A',k+'B') for k in ['normal1','normal2','normal5','package','slope']]
    for name, first, second in pairs:
        a = {int(r['trial']): r for r in trials if r['setting'] == first}
        b = {int(r['trial']): r for r in trials if r['setting'] == second}
        assert a.keys() == b.keys() == set(range(400))
        both = sum(a[i]['accepted'] == b[i]['accepted'] == '1' for i in a)
        signs = sum(a[i]['orientation'] == '-1' and b[i]['orientation'] == '1' for i in a)
        assert summary[name+'_pairs'] == dict(both_fits_accepted=both, reversal=signs)

    # Fit exact records without injecting the pole positions. The double fast
    # root has a genuine second-order term at the equal-width setting.
    controls = [design(u) for u in (1,0,-1)] + [matched_moment_control()]
    for p in controls:
        y = np.concatenate([scatter(GRID,p), np.broadcast_to(np.eye(2),(2,2,2))])
        pars, rms, converged = fit(GRID, y.reshape(-1,4))
        roots = poles(p)
        assert converged and rms < 1e-8
        # Relative tolerance matches the fitted-parameter stopping precision.
        np.testing.assert_allclose(pars[[1,3]], (roots[::2]-roots[1::2])**2,
                                   rtol=1e-5, atol=1e-6)
    p = matched_moment_control()
    np.testing.assert_allclose(moments(scatter(TONES,p)), [.03,.03], atol=1e-12)
    assert abs(gap(p)) < 1e-12
    print('Verified quartic roots, both double poles, matched-moment control, noiseless fits, '
          'three/four-tone inversions, wide-band limit and all paired trial counts.')


if __name__ == '__main__':
    main()
