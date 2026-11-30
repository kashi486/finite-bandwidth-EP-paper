"""Local nonlinear least-squares validation of the specified complex tail experiment.
NumPy only; signal energy and white-noise variance use the retained samples.
"""
import json
from pathlib import Path
import numpy as np
from fbep import common_aux


def basis(D,t):
    # Entire functions of D, with analytic limits at the EP.
    C=np.zeros_like(t,dtype=complex);Sn=C.copy();Cp=C.copy();Sp=C.copy()
    tc=np.ones_like(C);ts=t.astype(complex).copy()
    C+=tc;Sn+=ts
    for n in range(1,50):
        tc*=(-D*t*t/4)/((2*n)*(2*n-1))
        ts*=(-D*t*t/4)/((2*n+1)*(2*n))
        C+=tc;Sn+=ts
    if abs(D)>1e-5:
        u=np.sqrt(D+0j)
        Cp=-t*np.sin(u*t/2)/(4*u)
        Sp=t*np.cos(u*t/2)/(2*u*u)-np.sin(u*t/2)/(u**3)
    else:
        dc=-t*t/8+0j;ds=-t**3/24+0j
        Cp+=dc;Sp+=ds
        for n in range(2,25):
            dc*=(-D*t*t/4)*n/((n-1)*(2*n)*(2*n-1))
            ds*=(-D*t*t/4)*n/((n-1)*(2*n+1)*(2*n))
            Cp+=dc;Sp+=ds
    return C,Sn,Cp,Sp


def signal(th,t):
    z=th[0]+1j*th[1];D=th[2]+1j*th[3];a=th[4]+1j*th[5];b=th[6]+1j*th[7]
    C,S,_,_=basis(D,t)
    return np.exp(-1j*z*t)*(a*C+b*S)


def jacobian(th,t):
    z=th[0]+1j*th[1];D=th[2]+1j*th[3];a=th[4]+1j*th[5];b=th[6]+1j*th[7]
    C,S,Cp,Sp=basis(D,t);e=np.exp(-1j*z*t);s=e*(a*C+b*S)
    dz=-1j*t*s;dd=e*(a*Cp+b*Sp)
    return np.stack([dz,1j*dz,dd,1j*dd,e*C,1j*e*C,e*S,1j*e*S],1)


def reference(r,n=801):
    m=common_aux();A=m.full(r);ev,V=np.linalg.eig(A);Vi=np.linalg.inv(V)
    t=np.linspace(40/r,4.8,n)
    y=-6*np.einsum('k,kt,k->t',V[0],np.exp(-1j*np.outer(ev,t)),Vi[:,0])
    slow=ev[np.argsort(abs(ev+2.5j))[:2]];z=slow.mean();D=np.diff(slow)[0]**2
    C,S,_,_=basis(D,t);e=np.exp(-1j*z*t)
    a,b=np.linalg.lstsq(np.stack([e*C,e*S],1),y,rcond=None)[0]
    return np.array([z.real,z.imag,D.real,D.imag,a.real,a.imag,b.real,b.imag]),t,y


def real_design(J):return np.concatenate([J.real,J.imag],axis=0)


def fit(y,t,initial,joint=True):
    th=initial.copy();idx=np.arange(8) if joint else np.array([2,3])
    for iteration in range(50):
        residual=y-signal(th,t);cost=np.vdot(residual,residual).real
        J=real_design(jacobian(th,t)[:,idx]);scale=np.linalg.norm(J,axis=0)
        step=np.linalg.lstsq(J/scale,np.r_[residual.real,residual.imag],rcond=None)[0]/scale
        if np.linalg.norm(step)<1e-9:return th,True
        for frac in [1.,.5,.25,.125,.0625,.03125,.015625]:
            candidate=th.copy();candidate[idx]+=frac*step
            if candidate[1]>=0 or np.linalg.norm(candidate[2:4])>10:continue
            rr=y-signal(candidate,t)
            if np.vdot(rr,rr).real<cost:
                th=candidate;break
        else:return th,np.linalg.norm(step)<1e-6
    return th,False


def variance_bound(th,t,joint):
    J=real_design(jacobian(th,t));energy=np.sum(abs(signal(th,t))**2)
    idx=np.arange(8) if joint else np.array([2,3]);X=J[:,idx]*np.sqrt(2/energy)
    _,sv,Vh=np.linalg.svd(X,full_matrices=False)
    cov=(Vh.T/sv**2)@Vh
    delta_idx=[2,3] if joint else [0,1]
    return float(np.trace(cov[np.ix_(delta_idx,delta_idx)]))


def validate(trials=200):
    rng=np.random.default_rng(20261129);rows=[]
    for r in [30.,100.]:
        th,t,yfull=reference(r);s=signal(th,t);D=th[2]+1j*th[3]
        for joint in [False,True]:
            v=variance_bound(th,t,joint);snr=v/(.1*abs(D))**2
            for factor in [1.,10.]:
                actual_snr=snr*factor; sigma=np.sqrt(np.sum(abs(s)**2)/actual_snr)
                errors=[];fails=0
                for _ in range(trials):
                    noise=sigma/np.sqrt(2)*(rng.normal(size=len(t))+1j*rng.normal(size=len(t)))
                    init=th.copy();init[2:4]*=.9
                    if joint:init[:2]+=[.002,-.002];init[4:]*=1.001
                    est,ok=fit(yfull+noise,t,init,joint)
                    fails+=not ok;errors.append(est[2:4]-th[2:4])
                errors=np.array(errors);mse=np.mean(np.sum(errors**2,axis=1));bias=np.linalg.norm(errors.mean(0))
                rows.append({'r':r,'joint':joint,'snr_factor':factor,'trials':trials,'failures':fails,
                    'SNR_dB':float(10*np.log10(actual_snr)),'relative_RMSE':float(np.sqrt(mse)/abs(D)),
                    'relative_bias':float(bias/abs(D)),'MSE_over_CRB':float(mse/(v/actual_snr))})
                print(rows[-1],flush=True)
    return rows

if __name__=='__main__':
    rows=validate()
    (Path(__file__).resolve().parent.parent/'results/ringdown_validation.json').write_text(json.dumps({'seed':20261129,'rows':rows},indent=2))
    assert all(row['failures']<=4 and .65<row['MSE_over_CRB']<1.6 for row in rows)
