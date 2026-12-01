"""Independent swept-frequency pole recovery and simultaneous circuit offsets."""
import itertools
import json
from pathlib import Path
import numpy as np

from circuit import PROBE, design, gap, matrix, scatter, sigma
from simulate import LEADING, csv_file
from pole_estimator import fit

OUT = Path(__file__).resolve().parent
# A separate measurement: no three-tone fields are reused.
GRID = np.unique(np.r_[np.linspace(-18.15,18.15,62),np.linspace(-3.05,3.05,32)])
DWELL = .3
TRIALS = 400
# J, left total linewidth, inner detuning, induced loss, auxiliary detuning.
OFFSETS = {0: .0005, 1: .0015, 3: .00075, 5: .0005, 9: .005}
STRAY = .001


def shifted(u, coefficients):
    p = design(u)
    for (idx, width), sign in zip(OFFSETS.items(), coefficients):
        p[idx] += sign*width
    return p, coefficients[-1]*STRAY


def physical_scatter(w,p,stray):
    chi = np.linalg.inv(w[:,None,None]*np.eye(4)-matrix(p,stray))[:,:2,:2]
    return np.eye(2)-1j*PROBE*chi


def main():
    rng = np.random.default_rng(601237)
    corners = []
    trials = []
    report = {}
    example_sweeps = []
    for setting,u in [('A',1),('B',-1),('control1',0),('control2',0)]:
        for signs in (itertools.product([-1,1], repeat=6) if u else []):
            p,stray = shifted(u,signs)
            g = gap(p,stray)
            corners.append(dict(exchange=u, sign_code=''.join('+' if v>0 else '-' for v in signs),
                                real=g.real, imag=g.imag))
        for n in range(TRIALS):
            p,stray = shifted(u,rng.uniform(-1,1,6))
            s = physical_scatter(GRID,p,stray)
            gains = (1+rng.normal(0,1e-4,2))*np.exp(1j*rng.normal(0,.0002,2))
            s *= gains[:,None]*gains
            # Unfitted delayed reflection residual, independent phase at each port.
            echo = 2e-4*np.exp(1j*(2*np.pi*GRID[:,None]*.030+rng.uniform(-np.pi,np.pi,2)))
            s[:,[0,1],[0,1]] += echo
            s += sigma(DWELL)*(rng.normal(size=s.shape)+1j*rng.normal(size=s.shape))
            if n == 0:
                for w, field in zip(GRID,s):
                    row = dict(setting=setting, offset_MHz=w)
                    for i,j in itertools.product(range(2),repeat=2):
                        row[f'S{i+1}{j+1}_I'] = field[i,j].real
                        row[f'S{i+1}{j+1}_Q'] = field[i,j].imag
                    example_sweeps.append(row)
            pars, rms, converged = fit(GRID,s.reshape(len(GRID),4))
            slow = pars[0]+np.array([-1.,1.])*np.sqrt(pars[1])/2
            roots = np.r_[slow,pars[2:]]
            accepted = bool(converged and np.max(roots.imag)<0 and
                            min(slow.imag)>max(pars[2:].imag) and rms < 1.2*sigma(DWELL))
            actual, inferred = gap(p,stray),pars[1]
            directional = accepted and abs(inferred.real) > max(abs(inferred.imag),LEADING/2)
            trials.append(dict(setting=setting, exchange=u, trial=n,
                               true_real=actual.real, true_imag=actual.imag,
                               fit_real=inferred.real, fit_imag=inferred.imag, rms=rms,
                               accepted=int(accepted), orientation=int(np.sign(inferred.real)) if directional else 0))
        rs = [r for r in trials if r['setting']==setting]
        report[setting] = dict(accepted=sum(r['accepted'] for r in rs),
                               negative=sum(r['orientation']==-1 for r in rs),
                               positive=sum(r['orientation']==1 for r in rs))
        for k in ['fit_real','fit_imag','rms']:
            report[setting][k] = np.quantile([r[k] for r in rs],[.025,.50,.975]).tolist()
        if u:
            c = np.array([complex(r['real'],r['imag']) for r in corners if r['exchange']==u])
            report[setting].update(corner_real=[c.real.min(),c.real.max()],
                                   corner_max_imag=abs(c.imag).max(),
                                   corner_max_abs_shift=max(abs(c-gap(design(u)))))
    for key, first, second in [('exchange','A','B'),('stationary','control1','control2')]:
        left = [r for r in trials if r['setting']==first]
        right = [r for r in trials if r['setting']==second]
        report[key+'_pairs'] = dict(both_fits_accepted=sum(a['accepted']*b['accepted'] for a,b in zip(left,right)),
                                    reversal=sum(a['orientation']==-1 and b['orientation']==1 for a,b in zip(left,right)))
    csv_file('example_sweeps.csv', example_sweeps)
    np.testing.assert_allclose(physical_scatter(GRID,design(1),0.),scatter(GRID,design(1)),atol=1e-14)
    csv_file('pole_fit_trials.csv',trials)
    csv_file('joint_corners.csv',corners)
    report['points_per_column'] = len(GRID)
    (OUT/'pole_fit.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))


if __name__ == '__main__':
    main()
