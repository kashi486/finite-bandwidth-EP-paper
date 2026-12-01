"""Time-ordered synthetic sweeps. Run with python3 -B scan_drift.py."""
import itertools
import numpy as np
from circuit import PLANCK, IDENTITY, PROBE, TONES, contrast, design, gap, scatter, sigma
from measurement_limits import noise, read_poles
from pole_sweep import GRID
from simulate import csv_file

FS = 20       # samples/s; upper anti-alias limit 10 Hz
CAL = 30.     # seconds per isolated reflection; four per visit
TRIALS = 80


def protocol(t, order, cal=CAL):
    """Each tuple indexes one interval in the flux trace, including standards and calibrations."""
    events = []
    start = 0
    for visit in range(4):
        state = (0,0,1,1)[visit] if order=='AABB' else (0,1,1,0)[visit]
        def add(kind, i, port, duration):
            nonlocal start
            end = start+round(duration*FS)
            events.append((start,end,state,kind,i,port,visit))
            start = end
        for port,on in itertools.product(range(2),range(2)):
            add('cal',on,port,cal)
        for port in (0,1):
            add('ref',0,port,t)
        frequencies = list(range(len(GRID)))
        tones = list(range(3))
        ports = [0,1]
        if order=='ABBA':
            frequencies = list(range(0,len(GRID),2))+list(range(1,len(GRID),2))
            if visit%2:
                frequencies.reverse()
                tones.reverse()
                ports.reverse()
        for kind, indices in [('tone',tones),('grid',frequencies)]:
            for i,port in itertools.product(indices,ports):
                add(kind,i,port,t)
        for port in (0,1):
            add('ref',1,port,t)
    return list(map(np.array, zip(*events)))


def averaged_flux(rng, start, end, white):
    n = end[-1]
    f = np.fft.rfftfreq(n,1/FS)
    psd = np.zeros_like(f)
    psd[1:] = 1/f[1:]
    # Same pointwise variance before the dwell filter, including the real Nyquist bin.
    if white:
        psd[1:] = (psd[1:-1].sum()+.25*psd[-1])/(len(f)-2+.25)
    coeff = (rng.normal(size=(4,len(f))) + 1j*rng.normal(size=(4,len(f))))*np.sqrt(n*FS*psd/4)
    coeff[:,-1] = coeff[:,-1].real
    trace = np.fft.irfft(coeff,n=n)
    partial = np.pad(np.cumsum(trace,axis=1),((0,0),(1,0)))
    return ((partial[:,end]-partial[:,start])/(end-start)).T


def fields(w, p, flux):
    """Linear response evaluated at the dwell-mean parameters (first order in small drift)."""
    inner = .0002*flux[:,:2]  # MHz/uPhi0 = 0.2 GHz/Phi0
    coupler = flux[:,2:]
    aux = .0004*coupler
    g = np.sqrt(p[5:7]*p[7:9]/2) + .00010*coupler
    k = p[7:9]+.001*coupler
    gamma = 2*g*g/k
    diag = w[:,None]-inner+.5j*p[1:3] - g*g/(w[:,None]-aux+.5j*k)
    a,b = diag.T
    det = a*b-p[0]**2
    s = np.empty((len(w),2,2),complex)
    s[:,0,0] = 1-1j*PROBE*b/det
    s[:,1,1] = 1-1j*PROBE*a/det
    s[:,0,1] = s[:,1,0] = -1j*PROBE*p[0]/det
    return s,gamma


def kerr_columns(w,p,flux,ports):
    """At the low-power design point iterate the driven column with drift present."""
    pull = np.zeros((len(w),4))
    g = np.sqrt(p[5:7]*p[7:9]/2)+.0001*flux[:,2:]
    k = p[7:9]+.001*flux[:,2:]
    photon_flux = 10**(-16.5)/(PLANCK*6e9*2*np.pi*1e6)
    for _ in range(20):
        aux = w[:,None]-.0004*flux[:,2:]-pull[:,2:]+.5j*k
        diag = w[:,None]-.0002*flux[:,:2]-pull[:,:2]+.5j*p[1:3]-g*g/aux
        a,b = diag.T
        response = np.column_stack((np.where(ports==0,b,p[0]),np.where(ports==0,p[0],a)))
        response /= (a*b-p[0]**2)[:,None]
        n = photon_flux*PROBE*abs(np.column_stack((response,response*g/aux)))**2
        target = -3625/225*1e-6*(2*n.sum(axis=1,keepdims=True)-n)
        if np.max(abs(pull-target)) < 1e-11:
            return IDENTITY[:,ports].T-1j*PROBE*response
        pull = target
    raise RuntimeError('Low-power steady state did not converge')


def one_trial(rng, events, t, amp, white, u, combined=False):
    start,end,states,kind,idx,ports,visits = events
    flux = amp*averaged_flux(rng,start,end,white)
    noise_scale = np.sqrt(.84/4*10) if combined else 1.
    clock_mean = []
    accepted = []
    estimates, true_c, votes, biases, rms, loss = [], [], [], [], [], []
    scale = 1+rng.normal(0,.01,2)
    for state in (0,1):
        p = design((1-2*state)*u)
        records = {}
        for typ,w in [('tone',TONES),('grid',GRID),('ref',GRID[[0,-1]])]:
            mask = (states==state)&(kind==typ)
            i,j = idx[mask],ports[mask]
            s,_ = fields(w[i],p,flux[mask])
            obs = s[np.arange(len(i)),:,j] if typ!='ref' else IDENTITY[:,j].T
            if combined and typ != 'ref':
                obs = kerr_columns(w[i],p,flux[mask],j)
            arr = np.zeros((len(w),2,2),complex)
            np.add.at(arr,(i,j),obs/2)
            records[typ] = arr.swapaxes(-1,-2)
        true_c.append(contrast(records['tone']))
        sd = noise_scale*sigma(2*t)  # two visits averaged
        for s in records.values():
            s += noise(s.shape,rng,sd)
        estimates.append(contrast(records['tone'],scale))
        z,resid,ok,v = read_poles(records['grid'],records['ref'],sd)
        votes.append(v)
        accepted.append(ok)
        rms.append(resid/sd)
        biases.append(abs(z-gap(p)))
        mask = (states==state)&(kind=='grid')
        clock_mean.append(flux[mask,0].mean())
        # Isolated on/off reflections at the center, each with its own noise and drift.
        for visit in np.unique(visits[mask]):
            rs = np.zeros((2,2), complex)
            for k in np.flatnonzero((visits==visit)&(kind=='cal')):
                j,on = ports[k],idx[k]
                phi = flux[k,2+j]
                g = np.sqrt(p[5+j]*p[7+j]/2)+.0001*phi
                den = -.0002*flux[k,j]+.5j*p[1+j]
                if on:
                    den -= g*g/(-.0004*phi+.5j*(p[7+j]+.001*phi))
                rs[j,on] = 1-1j*PROBE/den + noise((),rng,noise_scale*sigma((end[k]-start[k])/FS))
            ga = PROBE*scale*np.diff(1/(1-rs),axis=1)[:,0].real
            loss.append(ga[0]-ga[1])
    a,b = estimates
    return [a,b,true_c[0],true_c[1],votes==[-1,1],*biases,*rms,
            clock_mean[0]-clock_mean[1],np.mean(loss[:2])-np.mean(loss[2:]),*accepted]


def main():
    rows = []
    np.testing.assert_allclose(fields(GRID,design(1),np.zeros((len(GRID),4)))[0],scatter(GRID,design(1)),atol=1e-14)
    for t,order in itertools.product((.3,3.),('AABB','ABBA')):
        events = protocol(t,order)
        for white,amp in [(False,0),(True,1),(False,1),(False,3),(False,10)]:
            for u in (0,1):
                rng = np.random.default_rng(8862 + 100*u)  # common random numbers for protocol comparisons
                results = np.array([one_trial(rng,events,t,amp,white,u) for _ in range(TRIALS)])
                a,b,ca,cb,rev,ga,gb,ra,rb,clock,loss,ok_a,ok_b = results.T
                rows.append(dict(dwell_s=t,sequence=order,noise='white' if white else 'flicker',amplitude=amp,
                                 u=u,trials=TRIALS,total_s=events[1][-1]/FS,relative=np.sum((a-b)>1/24),
                                 absolute=np.sum((a>1/48)&(b<-1/48)),reversals=int(rev.sum()),
                                 median_C_bias=np.median(ca-u/24),rms_C_bias=np.sqrt(np.mean((ca-u/24)**2)),
                                 rms_D_bias=np.sqrt(np.mean((ca-cb-u/12)**2)),
                                 gap_error_A_median=np.median(ga),gap_error_B_median=np.median(gb),
                                 residual_A_p95=np.quantile(ra,.95),clock_diff_sd_uPhi=np.std(clock),
                                 rms_cal_difference_kHz=np.sqrt(np.mean(loss**2))*1000,
                                 accepted_A=int(ok_a.sum()),accepted_B=int(ok_b.sum()),
                                 accepted_pairs=int((ok_a*ok_b).sum()),
                                 residual_rejected_pairs=int(((ra>=1.2)|(rb>=1.2)).sum())))
    csv_file('scan_drift.csv',rows)
    combined = []
    for u in (0,1):
        rng = np.random.default_rng(21925+u)
        events = protocol(.65,'ABBA',63.)
        data = np.array([one_trial(rng,events,.65,1,False,u,True) for _ in range(TRIALS)])
        for i,row in enumerate(data):
            a,b,ca,cb,v,ga,gb,ra,rb,clock,cal,ok_a,ok_b = row
            combined.append(dict(u=u, trial=i, total_s=events[1][-1]/FS, C_A=a, C_B=b,
                                 noiseless_C_A=ca,noiseless_C_B=cb,reversal=int(v),
                                 gap_error_A=ga,gap_error_B=gb,residual_A=ra,residual_B=rb))
    csv_file('combined_trials.csv',combined)


if __name__ == '__main__':
    main()
