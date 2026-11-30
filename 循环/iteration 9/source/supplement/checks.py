"""Run with the manuscript source directory on PYTHONPATH. Frequencies are in J units."""
import csv
import math
from pathlib import Path
import numpy as np
from audit import characteristic, fields
from verify import model
from round8 import fit
from round9 import GRIDS, checks
from paired_check import sample

HERE = Path(__file__).resolve().parent
SOURCE = Path(__import__('round9').__file__).resolve().parent

def limits(rate, n=8192):
    endpoints = []
    for end in (0., 1.):
        near, far = rate, end
        for _ in range(55):
            mid = np.clip((near+far)/2, 1e-16, 1-1e-16)
            kl = sum(p*math.log(p/q) for p,q in ((rate,mid),(1-rate,1-mid)) if p)
            if n*kl > math.log(2*738/.05):
                far = mid
            else:
                near = mid
        endpoints.append((near+far)/2)
    return endpoints

def grid():
    with (SOURCE/'sweep9.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    with (HERE/'paired_check.csv').open() as stream:
        paired = list(csv.DictReader(stream))
    records = []
    for case, a in [('weak',3e-5),('strong',3e-4)]:
        for f in np.arange(41)/40:
            row = next(r for r in paired if r['case']==case and float(r['f'])==f)
            for method,tones in [('T3',3),('T4',4),('D3',3)]:
                for h,key in zip(['swap','fixed_forward','fixed_reverse'],['swap','fixed1','fixed2']):
                    orig = next(r for r in rows if int(r['tones'])==tones and float(r['a'])==a and float(r['f'])==f and r['hyp']==h)
                    rate = float(orig['rate'])
                    if method=='T3':
                        assert rate==float(row['T_'+key])
                    if method=='D3':
                        rate = float(row['D_'+key])
                    records.append([case,f,method,h,round(rate*8192),rate,*limits(rate)])
    with (HERE/'joint_bounds_recomputed.csv').open('w', newline='') as stream:
        wr=csv.writer(stream)
        wr.writerow(['drift','f','method','hyp','count','rate','lo','hi'])
        wr.writerows(records)
    for method in ['T3','T4','D3']:
        for case in ['weak','strong']:
            subset=[r for r in records if r[0]==case and r[2]==method]
            triples=np.array([r[5:] for r in subset]).reshape(41,3,3)
            ok=(triples[:,0,1]>.9)&(triples[:,1:,2].max(axis=1)<.05)
            passed=np.flatnonzero(np.logical_and.accumulate(ok[::-1])[::-1])
            first=passed[0] if len(passed) else None
            print(method,case,first/40 if first else None,triples[first-1:first+1,0] if first else triples[-1,0], 'max FA',triples[:,1:,2].max())
    # NumPy's linearly interpolated 97.5th percentile exceeds the 3993rd order statistic.
    n=4096
    rank=math.floor((n-1)*.975)+1
    # At population tail .035, failure implies Bin(n,.035) <= n-rank.
    p=.035
    tail=sum(math.exp(math.lgamma(n+1)-math.lgamma(k+1)-math.lgamma(n-k+1)
             + k*math.log(p)+(n-k)*math.log1p(-p)) for k in range(n-rank+1))
    print('training rank, per-control failure, union',rank,tail,30*tail)

def baseline():
    def estimate(w,k,mask,err,phase):
        gain = np.exp(1j*err*mask) if phase else 1+err*mask
        S=np.array([fields(v,k) for v in w])*gain[None,:]*gain[:,None]
        return float(fit(w,S)[0])
    for w in GRIDS:
        for mask in [np.array([1,0]),np.ones(2)]:
            for phase in [False,True]:
                fun=lambda e:estimate(w,(30,30),mask,e,phase)
                step=1e-6
                coef=((fun(step)+fun(-step)-2*fun(0))/(2*step**2) if phase else (fun(step)-fun(-step))/(2*step))
                # First crossing for either sign, measured from zero.
                lo,hi=0,1e-8
                while max(abs(fun(hi)),abs(fun(-hi)))<1/60:
                    lo,hi=hi,hi*1.02
                for _ in range(45):
                    mid=(lo+hi)/2
                    if max(abs(fun(mid)),abs(fun(-mid)))<1/60: lo=mid
                    else: hi=mid
                pair=[estimate(w,k,mask,.0001,phase) for k in [(30,60),(60,30)]]
                print('baseline',len(w),mask,phase,'slope/curvature, tolerance, null and D error at 1e-4',coef,hi,fun(.0001),(pair[1]-pair[0])/2-1/6)

def poles():
    def slow(roots):
        u,v=sorted(roots,key=lambda z: abs(z+2.5j))[:2]
        return (u-v)**2
    for f in np.arange(1,41)/40:
        k=1/(1/40+np.array([1,-1])*f/120)
        gaps=[slow(characteristic(pair).roots()) for pair in (k,k[::-1])]
        assert gaps[0].real<0<gaps[1].real and max(abs(z.imag) for z in gaps)<1e-10
        if f in [.25,.5,.75,1]:print('gap',f,gaps)
    def perturbed(delta,mode):
        H=model(30,30)
        if mode=='loss': H[0,2]=H[2,0]=np.sqrt((.5+delta)*30/2)
        else: H[2,2]+=delta
        return slow(np.linalg.eigvals(H))
    for mode in ('loss','detuning'):
        for step in [1e-4,1e-5]:
            print(mode,step,(perturbed(step,mode)-perturbed(-step,mode))/(2*step))
    print('complex field difference at 5J',(fields(5,(30,60))-fields(5,(60,30)))[0,0])

def fisher():
    # Parameters: Re b, Im b, q, Re d, Im d (each L,R), J, scale s (L,R).
    params=np.array([0.,0.,-3.,-1.,7.5,15.,0.,0.,15.,30.,1.,1.,1.])
    for tones,sd,unknown in [(GRIDS[0],1.,False),(GRIDS[1],1.,False),(GRIDS[1],1.,True),(np.array([-25.,-5,5,25]),1.,False),(np.array([-25.,-5,5,25]),1.,True),
            (np.r_[GRIDS[1],-2.5,2.5],np.sqrt([4/3]*4+[2,2]),True)]:
        def observables(p):
            b=p[:2]+1j*p[2:4]
            q=p[4:6]
            d=p[6:8]+1j*p[8:10]
            h=np.tile(np.array([[0.,p[10]],[p[10],0.]],complex),(len(tones),1,1))
            h[:,[0,1],[0,1]]=b+q/(tones[:,None]+d)
            W=np.diag(p[11:]**-.5)
            S=(np.eye(2)-1j*W@np.linalg.inv(tones[:,None,None]*np.eye(2)-h)@W)/np.broadcast_to(sd,(len(tones),))[:,None,None]
            P=-10*np.diff(q/d**2).real.item()
            return np.r_[S.real.ravel(),S.imag.ravel(),P]
        for rel in [1e-5,1e-6]:
            deriv=[]
            for i in range(13 if unknown else 11):
                dp=np.zeros_like(params)
                dp[i]=rel*max(1,abs(params[i]))
                deriv.append((observables(params+dp)-observables(params-dp))/(2*dp[i]))
            jac=np.array(deriv).T
            assert np.linalg.matrix_rank(jac[:-1])==jac.shape[1]
            print('Fisher',tones,rel,1e-4*np.linalg.norm(jac[-1]@np.linalg.pinv(jac[:-1])))

def conditional():
    with (HERE/'paired_check.csv').open() as stream: cut=next(csv.DictReader(stream))
    for f in [.875,1.]:
        data=sample(f,8192,992341,.0003,.01,.002,.0001,chip=([-.009,.009],[.2,.5,.7,1.1]))
        for i,key in enumerate(['t_cut','d_cut']):
            print('chip',f,key,np.mean((data[:,i]>float(cut[key]))&(data[:,2]<=float(cut['gate'])),axis=-1))
    for half in [.005,.01]:
        row=next(r for r in csv.DictReader((HERE/'paired_check.csv').open()) if r['case']==('half_static' if half==.005 else 'strong'))
        f_est=6*(float(row['t_cut'])+9.125*2*half*(1-np.sqrt(.1)))
        for f in np.arange(np.floor(40*f_est)-2,np.ceil(40*f_est)+3)/40:
            data=sample(f,8192,980190,.0003,half,.002,.0001)
            print('scale',half,f_est,f,np.mean((data[0,0]>float(row['t_cut']))&(data[0,2]<=float(row['gate']))),flush=True)

if __name__=='__main__':
    checks()
    grid()
    poles()
    baseline()
    fisher()
    conditional()
