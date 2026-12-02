"""Joint loading and drift study. Python 3 and NumPy. Run in the numerical supplement directory."""
import csv
import json
from pathlib import Path
import numpy as np
from round8 import fit, HOLD, forward

GRIDS = [np.array([-5., 0, 5]), np.array([-16., -5, 5, 16])]
DRIFTS = [3e-5, 3e-4]
FRACTIONS = np.arange(41)/40
BETA, SIGMA = .05, 1e-4
N = 8192
BATCH = 256
# Two-sided simultaneous coverage by Chernoff inversion and a union bound.
LOG = np.log(2*len(GRIDS)*len(DRIFTS)*len(FRACTIONS)*3/.05)


def response(w, k, rate, phases, beta=BETA):
    """Eliminate each auxiliary CW/CCW doublet; invert four inner modes."""
    n = len(rate)
    z = w[None, :, None] + .5j*np.array(k)
    denominator = z*z-beta**2
    diagonal = (np.array(k)/4)*z/denominator
    cross = ((np.array(k)/4)/denominator)*beta
    links = np.exp(1j*phases)[:, None, :]
    # Order of inner modes is L+,R+,L-,R-. Intrinsic energy rates are 5,1.
    main = w[None, :, None]+.5j*(np.array([5,1])+rate[:,None,:])-diagonal
    A = np.zeros((n, len(w), 4, 4), complex)
    for j in range(2):
        A[:,:,j,j] = A[:,:,j+2,j+2] = main[:,:,j]
        A[:,:,j,j+2] = -beta*links[:,:,j]-cross[:,:,j]*links[:,:,j+2]
        A[:,:,j+2,j] = -beta*links[:,:,j].conj()-cross[:,:,j]*links[:,:,j+2].conj()
    A[:,:,0,1] = A[:,:,1,0] = A[:,:,2,3] = A[:,:,3,2] = -1.
    d = np.sqrt(rate)[:,None,:]
    return np.eye(2)-1j*d[:,:,:,None]*np.linalg.inv(A)[:,:,:2,:2]*d[:,:,None,:]


def checks():
    from verify import model
    phases = np.array([[.2,.5,.7,1.1]])
    k = np.array([30,60])
    w = np.r_[GRIDS[1], HOLD]
    nominal = np.ones((1,2))
    ref = forward(w,k,BETA,phases,0,phases[:,:2])
    np.testing.assert_allclose(response(w,k,nominal,phases),ref,atol=1e-12)
    rate = np.array([[.989,1.008]])
    H = model(*k)
    H[:2,:2] -= .5j*np.diag(rate[0]-1)
    V = np.diag(BETA*np.exp(1j*phases[0]))
    full = np.block([[H,V],[V.conj().T,H]])
    d = np.diag(np.sqrt(rate[0]))
    ref = np.eye(2)-1j*d@np.linalg.inv(w[:,None,None]*np.eye(8)-full)[:,:2,:2]@d
    np.testing.assert_allclose(response(w,k,rate,phases)[0],ref,atol=1e-12)
    p,_ = fit(GRIDS[1],response(GRIDS[1],k,rate,phases,0))
    np.testing.assert_allclose(p,-1/6,atol=1e-10)


def simulate(w, a, fraction, n, seed):
    """Same random profiles across fractions; each profile yields one pair per hypothesis."""
    rng = np.random.default_rng(seed)
    probes = np.r_[w,HOLD]
    k = 1/(1/40+np.array([1,-1])*fraction/120)
    sd = SIGMA*np.sqrt(np.r_[np.full(len(w),len(w)/3),2,2])
    records = []
    for start in range(0,n,BATCH):
        size = min(n-start,BATCH)
        phases = rng.uniform(0,2*np.pi,(size,4))
        offset = rng.uniform(-.01,.01,(size,2))
        observations = []
        for _ in range(2):
            rate = 1+offset+rng.uniform(-.002,.002,(size,2))
            theta = rng.uniform(0,2*np.pi,(size,1,2))
            gain = np.exp(a*np.exp(1j*theta)*probes[None,:,None]/16)
            shape = (size,len(probes),2,2)
            noise = sd[:,None,None]*(rng.normal(size=shape)+1j*rng.normal(size=shape))
            settings = []
            for pair in (k,k[::-1]):
                S = response(probes,pair,rate,phases)*gain[:,:,:,None]*gain[:,:,None,:]+noise
                P,pred = fit(w,S[:,:len(w)])
                R = np.sqrt(np.mean(abs(pred-S[:,len(w):])**2,axis=(1,2,3)))
                settings.append((P,R))
            observations.append(settings)
        batch = []
        for i,j in [(0,1),(0,0),(1,1)]:
            p,r = observations[0][i]
            q,s = observations[1][j]
            signed = np.minimum(-p,q)
            score = signed if i!=j else np.maximum(signed,np.minimum(p,-q))
            batch.append([score,np.maximum(r,s)])
        records.append(np.array(batch))
    return np.concatenate(records,axis=-1)


def limits(p):
    def endpoint(target):
        near, far = p,target
        for _ in range(54):
            q = np.clip((near+far)/2,1e-16,1-1e-16)
            kl = (p*np.log(p/q) if p else 0)+((1-p)*np.log((1-p)/(1-q)) if p<1 else 0)
            if N*kl>LOG: far=q
            else: near=q
        return (near+far)/2
    return endpoint(0.),endpoint(1.)


def main():
    checks()
    old = json.loads(Path('thresholds.json').read_text())
    rows = []
    thresholds = []
    for m,w in enumerate(GRIDS):
        frozen = next(t['residual'] for t in old if t['tones']==len(w) and t['sigma']==SIGMA)
        for level,a in enumerate(DRIFTS):
            base = 980000+1000*m+100*level
            controls = [simulate(w,a,f,4096,base+i)[1:] for i,f in enumerate((0,.5,1))]
            score,gate = np.max([np.quantile(x,[.975],axis=-1)[0,:,0].max() for x in controls]), max(np.quantile(x[:,1],.99,axis=-1).max() for x in controls)
            score = max(0.,score)
            thresholds.append(dict(tones=len(w),a=a,score=score,gate=gate,old_gate=frozen))
            for f in FRACTIONS:
                data = simulate(w,a,f,N,base+90)
                for (s,r),hyp in zip(data,['swap','fixed_forward','fixed_reverse']):
                    count = int(((s>score)&(r<=gate)).sum())
                    lo,hi = limits(count/N)
                    rows.append(dict(tones=len(w),a=a,f=f,A=f/6,hyp=hyp,n=N,count=count,rate=count/N,lo=lo,hi=hi,old_gate_rate=np.mean((s>score)&(r<=frozen)),pass_gate=np.mean(r<=gate)))
            print(thresholds[-1], flush=True)
    Path('thresholds9.json').write_text(json.dumps(thresholds,indent=2))
    with open('sweep9.csv','w') as fh:
        writer=csv.DictWriter(fh,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


if __name__=='__main__':
    main()
