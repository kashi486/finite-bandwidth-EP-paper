"""Synthetic readout stress tests. Frequencies in cyclic MHz, powers at the chip."""
import itertools
import numpy as np
from circuit import (BOLTZMANN, PLANCK, PROBE, TONES, contrast, design, gap,
                     matrix, poles, scatter, sigma)
from pole_estimator import fit
from pole_sweep import GRID
from simulate import LEADING, csv_file

FOUR = np.array([-8., -2., 2., 8.])
IDENTITY = np.eye(2)
GAP_BUDGET = .1 * LEADING


def noise(shape, rng, sd):
    return sd * (rng.normal(size=shape) + 1j*rng.normal(size=shape))


def read_poles(device, refs, sd):
    p, rms, converged = fit(GRID, np.concatenate([device, refs]).reshape(-1, 4))
    slow = p[0] + np.array([-1, 1])*np.sqrt(p[1])/2
    fast = p[2] + np.array([-1, 1])*np.sqrt(p[3])/2
    accepted = converged and max(slow.imag) < 0 and min(slow.imag) > max(fast.imag) and rms < 1.2*sd
    direction = int(np.sign(p[1].real)) if accepted and abs(p[1].real) > max(abs(p[1].imag), LEADING/2) else 0
    return p[1], rms, bool(accepted), direction


def four_contrast(s, scale, w):
    y = w[:, None] - PROBE*scale[..., None, :]*np.linalg.inv(1j*(s-IDENTITY)).diagonal(axis1=-2, axis2=-1)
    slopes = np.diff(y, axis=-2)/np.diff(w)[:, None]
    curv = np.diff(slopes, axis=-2)/(w[2:]-w[:-2])[:, None]
    a, b = np.moveaxis(curv, -2, 0)
    d = (w[3]*b-w[0]*a)/(a-b)
    q = a*(w[0]+d)*(w[1]+d)*(w[2]+d)
    inferred = 1-slopes[..., 0, :]-q/((w[0]+d)*(w[1]+d))
    m = -q/(inferred*d*d)
    return (m[..., 0]-m[..., 1]).real


def calibration(delays=(0.,20.), filename='calibration_limits.csv'):
    rng = np.random.default_rng(81021)
    rows = []
    for w in (TONES, FOUR, np.array([-6., -1.5, 1.5, 6.])):
        for prec, dwell, ps in itertools.product((.005, .01, .02), (.03, .3, 3., 30., 300.), delays):
            def pair(u):
                n = 2400
                shared = 1 + rng.normal(0, prec, (n, 2))
                estimates = []
                for sign in (1, -1):
                    p = design(sign*u)
                    p[3] = .0006
                    p[9] = .004
                    shape = (n, len(w), 2, 2)
                    # Residual delay is independent between bias visits.
                    delay = rng.normal(0, ps*1e-6, (n, 1, 2))
                    gain = np.exp(2j*np.pi*w[:, None]*delay)
                    obs = scatter(w, p)*gain[..., :, None]*gain[..., None, :] + noise(shape, rng, sigma(dwell))
                    estimates.append(contrast(obs, shared[:, None, :]) if len(w)==3 else four_contrast(obs, shared, w))
                return np.array(estimates)
            null = pair(0.)
            dt = np.quantile(null[0]-null[1], .95)
            ct = np.quantile(abs(null), .975)
            for u in (0, .25, .5, .75, 1):
                a,b = pair(u)
                rows.append(dict(tones=len(w), outer_MHz=w[-1], delay_ps=ps, static_rms=prec, dwell_s=dwell,
                                 u=u, trials=len(a), threshold_D=dt, threshold_C=ct,
                                 relative=np.sum(a-b>dt), absolute=np.sum((a>ct)&(b<-ct)),
                                 median_D=np.median(a-b), sd_D=np.std(a-b), sd_C_A=np.std(a)))
    csv_file(filename, rows)


def driven(w, p, dbm, k_hz):
    """Two independent single-source steady states, all four modes share a Kerr element."""
    base = w[:,None,None]*np.eye(4)-matrix(p)
    flux = 10**((dbm-30)/10)/(PLANCK*6e9*2*np.pi*1e6)
    fields = np.empty((len(w),2,2), complex)
    max_n = 0.
    kerr_matrix = -k_hz*1e-6*(2*np.ones((4,4))-np.eye(4))
    for port in range(2):
        pull = np.zeros((len(w),4))
        for i in range(200):
            a = np.linalg.inv(base-pull[:,:,None]*np.eye(4))[:,:,port]
            n = flux*PROBE*abs(a)**2
            target = -k_hz*1e-6*(2*n.sum(axis=1, keepdims=True)-n)
            if np.max(abs(target-pull)) < 1e-11:
                break
            pull = (pull+target)/2
        else:
            raise RuntimeError('Steady-state iteration failed')
        # Linearize the time-domain equations about this particular driven state.
        alpha = np.sqrt(flux*PROBE)*a
        linear = -base + pull[:,:,None]*np.eye(4) + alpha[:,:,None]*kerr_matrix*alpha[:,None,:].conj()
        mixing = alpha[:,:,None]*kerr_matrix*alpha[:,None,:]
        generator = np.concatenate((np.concatenate((linear,mixing),axis=2),
                                    np.concatenate((-mixing.conj(),-linear.conj()),axis=2)),axis=1)
        assert np.max(np.linalg.eigvals(generator).imag) < 0
        fields[:,:,port] = IDENTITY[:,port] - 1j*PROBE*a[:,:2]
        max_n = max(max_n, n.max())
    return fields, max_n


def kerr():
    rng = np.random.default_rng(6460)
    rows = []
    grid = np.r_[TONES,GRID]
    for k,dbm,detune in itertools.product((0., 10., 50., 200., 1000., 3625., 3625/225),
                                          (-155,-145,-135,-125,-117), (0., .0006)):
        state_rows = []
        votes = []
        for u in (1,-1):
            p = design(u)
            p[3] = detune
            s, n = driven(grid, p, dbm, k)
            if k == 0:
                np.testing.assert_allclose(s, scatter(grid,p), atol=1e-12)
            refs = np.broadcast_to(IDENTITY,(2,2,2))
            # Constant effective SNR, with dwell adjusted for incident power.
            sd = sigma(.3)
            g, rms, _, _ = read_poles(s[3:],refs,sd)
            orientations = []
            accepted = 0
            for _ in range(32):
                _,_,ok,direction = read_poles(s[3:]+noise(s[3:].shape,rng,sd),refs+noise(refs.shape,rng,sd),sd)
                accepted += ok
                orientations.append(direction)
            votes.append(np.array(orientations))
            shift = g-gap(p)
            state_rows.append(dict(u=u,K_Hz=k,power_dBm=dbm,inner_detune_MHz=detune,nmax=n,
                                   C_bias=contrast(s[:3])-contrast(scatter(TONES,p)),
                                   gap_bias_real=shift.real,gap_bias_imag=shift.imag,
                                   reciprocity=np.max(abs(s[:,0,1]-s[:,1,0])),rms_noiseless=rms,
                                   accepted=accepted,trials=32))
        for row in state_rows:
            row['paired_reversal'] = np.sum((votes[0]==-1)&(votes[1]==1))
            rows.append(row)
    csv_file('kerr_limits.csv', rows)


def echo():
    """Real carrier reflection on left drain; retune static external loading at line center."""
    rows = []
    for u,r,ns in itertools.product((1,-1),geom(.001,.3,19),geom(.1,30,21)):
        p = design(u)
        h = matrix(p)
        ke = p[7]-.010
        # Y=(1-r*e^iwt)/(1+r*e^iwt); restore the intended kappa(0).
        def delta(z):
            phase = r*np.exp(2j*np.pi*z*ns*1e-3)
            return ke*((1-phase)/(1+phase)*(1+r)/(1-r)-1)
        # Contour moments recover both roots even at a change of orientation.
        # The load admittance has no pole within this contour for the tested r,T.
        def det(z):
            x,y,l,b = [z-v for v in np.diag(h)]
            l += .5j*delta(z)
            return ((x*l-h[0,2]**2)*(y*b-h[1,3]**2)-p[0]**2*l*b)
        radial = .95*np.exp(2j*np.pi*np.arange(1024)/1024)
        z = -1.40j + radial
        weight = radial*(det(z+1e-6)-det(z-1e-6))/(2e-6*det(z))
        count = weight.mean().real
        squared_gap = 2*np.mean(z*z*weight)-np.mean(z*weight)**2
        m = 2*p[5]/p[7]
        dm = m*ke*2*np.pi*ns*1e-3*r/(1-r*r)
        pencil = TONES[:,None,None]*np.eye(4)-h
        pencil[:,2,2] += .5j*delta(TONES)
        s = IDENTITY-1j*PROBE*np.linalg.inv(pencil)[:,:2,:2]
        rows.append(dict(u=u,r=r,delay_ns=ns,delta_M_left=dm,
                         delta_C=contrast(s)-contrast(scatter(TONES,p)),
                         contour_count=count,abs_gap_bias=abs(squared_gap-gap(p)) if abs(count-2)<1e-7 else np.nan))
    csv_file('load_echo.csv',rows)


def geom(a,b,n):
    return np.unique(np.r_[np.geomspace(a,b,n), .1 if b<1 else [2.,10.,30.]])


def loss_map():
    rows = []
    # Physical changes include a common unknown per-side 3-kHz induced-loss offset.
    rng = np.random.default_rng(3108)
    for u,step,dwell in itertools.product((0,.25,.5,1),(0, .01, .05, .125),(.30,3.)):
        ok_pole = ok_joint = ok_diff = 0
        for _ in range(64):
            inferred = 1 + rng.normal(0,.01,2)
            shared = rng.normal(0,.003,2)
            vals, dirs = [], []
            for sign in (1,-1):
                p = design(sign*u)
                p[1] += sign*step
                p[5:7] += shared
                s = scatter(GRID,p)
                refs = np.broadcast_to(IDENTITY,(2,2,2))
                sd = sigma(dwell)
                _,_,_,v = read_poles(s+noise(s.shape,rng,sd),refs+noise(refs.shape,rng,sd),sd)
                dirs.append(v)
                st = scatter(TONES,p)
                vals.append(contrast(st+noise(st.shape,rng,sd),inferred))
            pd = dirs == [-1,1]
            ok_pole += pd
            # An engineering guard band of half the ideal full exchange in D.
            diff = vals[0]-vals[1] > 1/24
            ok_diff += diff
            ok_joint += pd and diff
        rows.append(dict(u=u,k1_halfstep_MHz=step,dwell_s=dwell,trials=64,pole=ok_pole,
                         contrast_guard=ok_diff,joint=ok_joint))
    csv_file('loss_exchange.csv',rows)
    corners = []
    for u,width in itertools.product((0,1,-1),(.005,.010)):
        for signs in itertools.product((-1,1),repeat=2):
            p = design(u)
            p[5:7] += width*np.asarray(signs)
            z = gap(p)
            corners.append(dict(u=u,GammaL_offset_MHz=width*signs[0],GammaR_offset_MHz=width*signs[1],
                                exact_gap_real=z.real,exact_gap_imag=z.imag))
    csv_file('loss_corners.csv',corners)


if __name__ == '__main__':
    import sys
    for name in sys.argv[1:] or ['calibration','delay','kerr','echo','loss_map']:
        {'calibration':calibration, 'delay':lambda: calibration((.5,2.),'four_delay_limits.csv'), 'kerr':kerr,'echo':echo,'loss_map':loss_map}[name]()
