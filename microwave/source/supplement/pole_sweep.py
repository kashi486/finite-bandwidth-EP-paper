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
# Cyclic MHz. Delta2 is the frequency origin. The last two offsets are stray links.
INDICES = [0, 1, 2, 3, 5, 6, 9, 10]
WIDTH = .8 * .001 * np.array([.50, 1.50, 1.50, .75, .50, .50, 5., 5., 1., 1.])


def matched_moment_control():
    """A stationary slow double root with distinct fast roots and equal moments."""
    p = design(1)
    p[5:7] = .015*p[7:9]
    lo, hi = 3., 3.5
    p[1] = hi
    assert gap(p).real < 0
    p[1] = lo
    assert gap(p).real > 0
    for _ in range(48):
        p[1] = (lo + hi)/2
        if gap(p).real > 0:
            lo = p[1]
        else:
            hi = p[1]
    return p


def shifted(u, coefficients, loss_step=0., nominal=None):
    p = design(u) if nominal is None else nominal.copy()
    offsets = coefficients * WIDTH
    p[INDICES] += offsets[:-2]
    p[1] += loss_step
    return p, offsets[-2:]


def response_matrix(p, stray, mismatch):
    h = matrix(p, stray)
    if mismatch == 'package':
        h = np.pad(h, ((0, 1), (0, 1)))
        h[4,4] = 6 - 4j
        h[1,4] = h[4,1] = .20
    elif mismatch == 'slope':
        # Local model kappa_L(nu)=kappa_L(0)+slope*nu on the measured band.
        # Divide the auxiliary row of the linear pencil by its frequency coefficient.
        slope = .02*p[7]/GRID[-1]
        h[2] /= 1 + .5j*slope
    return h


def physical_scatter(w, h):
    chi = np.linalg.inv(w[:,None,None]*np.eye(len(h))-h)[:,:2,:2]
    return np.eye(2)-1j*PROBE*chi


def example_rows(setting, kind, frequencies, fields):
    for w, field in zip(frequencies, fields):
        row = dict(setting=setting, kind=kind, offset_MHz=w)
        for i,j in itertools.product(range(2),repeat=2):
            row[f'S{i+1}{j+1}_I'] = field[i,j].real
            row[f'S{i+1}{j+1}_Q'] = field[i,j].imag
        yield row


def main():
    rng = np.random.default_rng(601237)
    corners = []
    trials = []
    report = {}
    example_sweeps = []
    conditions = [('A',1), ('B',-1), ('control1',0), ('control2',0), ('lossA',0), ('lossB',0)]
    conditions += [(f'normal{scale}{side}', u) for scale in (1,2,5) for side,u in [('A',1),('B',-1)]]
    conditions += [('longA',1), ('longB',-1), ('longControl1',0), ('longControl2',0)]
    conditions.extend([('matched1',0), ('matched2',0)])
    conditions += [(kind+side, u) for kind in ('package','slope') for side,u in [('A',1),('B',-1)]]
    matched = matched_moment_control()
    for setting,u in conditions:
        dwell = 3.0 if setting.startswith('long') else DWELL
        for signs in (itertools.product([-1,1], repeat=10) if setting in ("A","B") else []):
            p,stray = shifted(u,signs)
            g = gap(p,stray)
            corners.append(dict(exchange=u, sign_code=''.join('+' if v>0 else '-' for v in signs),
                                real=g.real, imag=g.imag))
        for n in range(TRIALS):
            if setting.startswith('normal'):
                coefficients = rng.normal(size=10) * int(setting[6])
            else:
                coefficients = rng.uniform(-1,1,10)
            p,stray = shifted(u,coefficients,{'lossA':.125,'lossB':-.125}.get(setting,0.),
                              matched if setting.startswith('matched') else None)
            h = response_matrix(p, stray, setting[:-1])
            s = physical_scatter(GRID,h)
            gains = (1+rng.normal(0,1e-4,2))*np.exp(1j*rng.normal(0,.0002,2))
            delay_us = rng.normal(0,20e-6,2)
            gain = gains * np.exp(2j*np.pi*GRID[:,None]*delay_us)
            s *= gain[:,:,None]*gain[:,None,:]
            s[:,[0,1],[1,0]] += 2e-4*np.exp(1j*rng.uniform(-np.pi,np.pi,2))
            # Unfitted delayed reflection residual, independent phase at each port.
            echo = 2e-4*np.exp(1j*(2*np.pi*GRID[:,None]*.030+rng.uniform(-np.pi,np.pi,2)))
            s[:,[0,1],[0,1]] += echo
            s += sigma(dwell)*(rng.normal(size=s.shape)+1j*rng.normal(size=s.shape))
            # Bracketing open-port / isolation references, after transfer to the chip plane.
            direct = np.eye(2) * gain[[0,-1],:,None]*gain[[0,-1],None,:]
            direct += sigma(dwell)*(rng.normal(size=direct.shape)+1j*rng.normal(size=direct.shape))
            observation = np.concatenate((s, direct)).reshape(-1,4)
            if n == 0:
                example_sweeps.extend(example_rows(setting,'device',GRID,s))
                example_sweeps.extend(example_rows(setting,'reference',GRID[[0,-1]],direct))
            pars, rms, converged = fit(GRID,observation)
            slow = pars[0]+np.array([-1.,1.])*np.sqrt(pars[1])/2
            fast = pars[2]+np.array([-1.,1.])*np.sqrt(pars[3])/2
            roots = np.r_[slow,fast]
            accepted = bool(converged and np.max(roots.imag)<0 and
                            min(slow.imag)>max(fast.imag) and rms < 1.2*sigma(dwell))
            physical_poles = np.linalg.eigvals(h)
            slow_indices = np.argsort(-physical_poles.imag)[:2]
            actual = np.diff(physical_poles[slow_indices])[0]**2
            inferred = pars[1]
            directional = accepted and abs(inferred.real) > max(abs(inferred.imag),LEADING/2)
            trials.append(dict(setting=setting, exchange=u, trial=n,
                               dwell_s=dwell, true_real=actual.real, true_imag=actual.imag,
                               fit_real=inferred.real, fit_imag=inferred.imag, rms=rms,
                               accepted=int(accepted), orientation=int(np.sign(inferred.real)) if directional else 0))
        rs = [r for r in trials if r['setting']==setting]
        report[setting] = dict(accepted=sum(r['accepted'] for r in rs),
                               negative=sum(r['orientation']==-1 for r in rs),
                               positive=sum(r['orientation']==1 for r in rs))
        for k in ['fit_real','fit_imag','rms']:
            values = [r[k] for r in rs if r['accepted']]
            report[setting][k] = np.quantile(values,[.025,.50,.975]).tolist() if values else None
        if setting in ("A","B"):
            c = np.array([complex(r['real'],r['imag']) for r in corners if r['exchange']==u])
            report[setting].update(corner_real=[c.real.min(),c.real.max()],
                                   corner_max_imag=abs(c.imag).max(),
                                   corner_max_abs_shift=max(abs(c-gap(design(u)))))
    pairs = [('exchange','A','B'), ('stationary','control1','control2'),
             ('loss','lossA','lossB'), ('long','longA','longB'),
             ('longStationary','longControl1','longControl2'), ('matched','matched1','matched2')]
    pairs.extend((kind,kind+'A',kind+'B') for kind in ('normal1','normal2','normal5','package','slope'))
    for key, first, second in pairs:
        left = [r for r in trials if r['setting']==first]
        right = [r for r in trials if r['setting']==second]
        report[key+'_pairs'] = dict(both_fits_accepted=sum(a['accepted']*b['accepted'] for a,b in zip(left,right)),
                                    reversal=sum(a['orientation']==-1 and b['orientation']==1 for a,b in zip(left,right)))
    csv_file('example_sweeps.csv', example_sweeps)
    np.testing.assert_allclose(physical_scatter(GRID,matrix(design(1))),scatter(GRID,design(1)),atol=1e-14)
    csv_file('pole_fit_trials.csv',trials)
    csv_file('joint_corners.csv',corners)
    report['points_per_column'] = len(GRID)
    (OUT/'pole_fit.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))


if __name__ == '__main__':
    main()
