"""Reproduce the paired-score and sensitivity scans with the archived model."""
import csv
import sys

import numpy as np
import round9 as sim

w = sim.GRIDS[0]
probes = np.r_[w, sim.HOLD]

def sample(f, n, seed, a, static, jitter, noise, chip=None):
    rng = np.random.default_rng(seed)
    k = 1 / (1/40 + np.array([1, -1]) * f/120)
    chunks = []
    for start in range(0, n, sim.BATCH):
        size = min(sim.BATCH, n - start)
        phases = rng.uniform(0, 2*np.pi, (size, 4))
        offset = rng.uniform(-static, static, (size, 2))
        if chip is not None:
            offset[:] = chip[0]
            phases[:] = chip[1]
        obs = []
        for _ in range(2):
            rate = 1 + offset + rng.uniform(-jitter, jitter, (size, 2))
            theta = rng.uniform(0, 2*np.pi, (size, 1, 2))
            gain = np.exp(a*np.exp(1j*theta)*probes[None,:,None]/16)
            shape = (size, len(probes), 2, 2)
            err = noise*np.sqrt([1,1,1,2,2])[:,None,None]*(rng.normal(size=shape)+1j*rng.normal(size=shape))
            settings = []
            for ordering in (k,k[::-1]):
                field = sim.response(probes,ordering,rate,phases)*gain[:,:,:,None]*gain[:,:,None,:]+err
                p,pred = sim.fit(w,field[:,:3])
                settings.append((p,np.sqrt(np.mean(abs(pred-field[:,3:])**2,axis=(1,2,3)))))
            obs.append(settings)
        rows = []
        for i,j in ((0,1),(0,0),(1,1)):
            p,r = obs[0][i]
            q,s = obs[1][j]
            d = (q-p)/2
            t = np.minimum(-p,q)
            if i==j:
                d = abs(d)
                t = np.maximum(t,np.minimum(p,-q))
            rows.append([t,d,np.maximum(r,s)])
        chunks.append(rows)
    return np.concatenate(chunks,axis=-1)

def run(writer, out, case, params, seed, grid):
    controls = [sample(f,4096,seed+i,*params)[1:] for i,f in enumerate((0,.5,1))]
    t,d,r = np.max([np.stack([np.quantile(c[:,i],q,axis=-1) for i,q in enumerate((.975,.975,.99))]) for c in controls],axis=(0,2))
    for f in grid:
        data = sample(f,8192,seed+90,*params)
        rates = [np.mean((data[:,i]>cut)&(data[:,2]<=r),axis=-1) for i,cut in enumerate((max(0,t),d))]
        writer.writerow([case,f,t,d,r,*rates[0],*rates[1]])
        out.flush()

if __name__ == '__main__':
    sim.checks()
    out = sys.stdout
    wr = csv.writer(out, lineterminator="\n")
    wr.writerow(['case','f','t_cut','d_cut','gate','T_swap','T_fixed1','T_fixed2','D_swap','D_fixed1','D_fixed2'])
    for case,params,seed in [('strong',(.0003,.01,.002,.0001),980100),('weak',(.00003,.01,.002,.0001),980000)]:
        run(wr,out,case,params,seed,np.arange(41)/40)
    for case,params in [('half_static',(.0003,.005,.002,.0001)),('half_jitter',(.0003,.01,.001,.0001)),('half_noise',(.0003,.01,.002,.00005))]:
        run(wr,out,case,params,980100,[.30,.85])
