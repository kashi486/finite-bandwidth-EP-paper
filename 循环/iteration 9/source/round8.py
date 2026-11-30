"""Round 8. Run OPENBLAS_NUM_THREADS=1 python3 round8.py. J=1."""
import csv
import json
import numpy as np
from verify import model
from audit import fields
I=np.eye(2)
HOLD=np.array([-2.5,2.5])
DEV=256
REPS=8
SEED=284605
LEVELS=[(0.,0.),(.02,0.),(.05,0.),(.1,0.),(.2,0.),(0.,.0001),(0.,.0003),(0.,.001),(0.,.003),(.05,.0003),(.1,.001),(.2,.003)]


def forward(w,k,b,phi,amp,theta):
    n=len(phi)
    H=np.zeros((n,8,8),complex)
    H[:,:4,:4]=H[:,4:,4:]=model(*k)
    link=b*np.exp(1j*phi)
    for j in range(4):
        H[:,j,4+j]=link[:,j]
        H[:,4+j,j]=link[:,j].conj()
    G=np.linalg.inv(w[None,:,None,None]*np.eye(8)-H[:,None,:,:])
    S=I-1j*G[:,:,:2,:2]
    # Complex residual after center calibration. Each single pass has log-gain
    # plus phase amp*w/16; a through path encounters two factors.
    gain=np.exp(amp*np.exp(1j*theta)[:,None,:]*w[None,:,None]/16)
    return gain[:,:,:,None]*S*gain[:,:,None,:]


def fit(w,y):
    F=w[:,None,None]*I-np.linalg.inv(1j*(y-I))
    f=F.diagonal(axis1=-2,axis2=-1)
    if len(w)==3:
        O=(f[...,2,:]-f[...,0,:])/2
        E=(f[...,2,:]+f[...,0,:])/2-f[...,1,:]
        d=-w[-1]*O/E
        q=-O*(d**2-w[-1]**2)/w[-1]
        M=(O-E**2/O)/w[-1]
        slope=np.zeros_like(M)
    else:
        v=np.diff(f,axis=-2)/np.diff(w)[:,None]
        c=np.diff(v,axis=-2)/(w[2:]-w[:-2])[:,None]
        a,b=c[...,0,:],c[...,1,:]
        d=(w[-1]*b-w[0]*a)/(a-b)
        q=a*np.prod(w[:3,None]+d[...,None,:],axis=-2)
        slope=v[...,0,:]+q/((w[0]+d)*(w[1]+d))
        M=-q/(d**2*(1-slope))
    const=f[...,0,:]-slope*w[0]-q/(w[0]+d)
    diag=const[...,None,:]+HOLD[:,None]*slope[...,None,:]+q[...,None,:]/(HOLD[:,None]+d[...,None,:])
    Z=np.repeat(F.mean(axis=-3)[...,None,:,:],2,axis=-3)
    Z[...,0,0]=diag[...,0]
    Z[...,1,1]=diag[...,1]
    pred=I-1j*np.linalg.inv(HOLD[:,None,None]*I-Z)
    return -10*(M[...,0]-M[...,1]).real,pred


def sample(w,noise,b,amp,truth,mode,seed,n=DEV,reps=REPS,null_pair=(30,30)):
    rng=np.random.default_rng(seed)
    allw=np.r_[w,HOLD]
    phase=rng.uniform(0,2*np.pi,(n,4))
    theta=rng.uniform(0,2*np.pi,(n,2))
    estimates=[]
    errors=[]
    for setting in range(2):
        if setting and mode=='redrawn':
            theta=rng.uniform(0,2*np.pi,(n,2))
        k=([(30,60),(60,30)] if truth else [null_pair,null_pair])[setting]
        noiseless=forward(allw,k,b,phase,amp,theta)
        shape=(n,reps,len(allw),2,2)
        # Fit: 75% budget, shared over tones. Validation: 25% over two tones.
        sd=noise*np.sqrt(np.r_[np.full(len(w),len(w)/3),np.full(2,2.)])
        noisy=noiseless[:,None]+sd[:,None,None]*(rng.normal(size=shape)+1j*rng.normal(size=shape))
        P,pred=fit(w,noisy[:,:,:len(w)])
        estimates.append(P)
        errors.append(np.sqrt(np.mean(abs(pred-noisy[:,:,len(w):])**2,axis=(-3,-2,-1))))
    return (estimates[1]-estimates[0])/2,np.maximum(*errors),np.stack(estimates)


def rate(mask):
    fractions=mask.mean(axis=1)
    return float(fractions.mean()),float(fractions.std(ddof=1)/np.sqrt(len(fractions)))


def checks():
    w=np.array([-16.,-5,0,2.5,5.,16])
    k=(30,60); zero=np.zeros((1,4))
    pure=forward(w,k,0,zero,0,zero[:,:2])[0]
    np.testing.assert_allclose(pure,[fields(t,k) for t in w],atol=1e-12)
    for tones in (np.array([-5.,0,5]),np.array([-16.,-5,5,16])):
        p,z=fit(tones,np.array([fields(t,k) for t in tones]))
        np.testing.assert_allclose(p,-1/6,atol=1e-11)
        np.testing.assert_allclose(z,[fields(t,k) for t in HOLD],atol=1e-12)
    # Schur-eliminate counterpropagating modes independently.
    phi=np.arange(4.)[None,:]
    H=model(*k); V=np.diag(.1*np.exp(1j*phi[0]))
    for t,S in zip(w,forward(w,k,.1,phi,0,zero[:,:2])[0]):
        A=t*np.eye(4)-H
        G=np.linalg.inv(A-V@np.linalg.inv(A)@V.conj().T)
        np.testing.assert_allclose(S,I-1j*G[:2,:2],atol=1e-12)


def main():
    checks()
    rows=[]; thresholds=[]
    for m,w in enumerate((np.array([-5.,0,5]),np.array([-16.,-5,5,16]))):
        for ni,noise in enumerate((1e-5,1e-4)):
            key=SEED+100000*m+10000*ni
            D,R,_=sample(w,noise,0,0,False,'fixed',key,n=1024,reps=8)
            crit=np.quantile(abs(D),.95)
            _,R1,_=sample(w,noise,0,0,True,'fixed',key+1,n=1024,reps=8)
            tol=max(np.quantile(R,.95),np.quantile(R1,.95))
            thresholds.append(dict(tones=len(w),sigma=noise,contrast=crit,residual=tol))
            for li,(b,amp) in enumerate(LEVELS):
                for mode in (('fixed','redrawn') if amp else ('fixed',)):
                    for truth in (False,True):
                        # Same seed convention; independent noise coordinates for each tone grid.
                        seed=SEED+500000+ni*10000+li*20+2*int(mode=='redrawn')+int(truth)
                        D,R,P=sample(w,noise,b,amp,truth,mode,seed)
                        detection=(D>crit) if truth else (abs(D)>crit)
                        passed=R<=tol
                        orient=(P[0]<-1/12)&(P[1]>1/12)
                        reverse=(P[0]>1/12)&(P[1]<-1/12)
                        target=orient if truth else orient|reverse
                        row=dict(tones=len(w),sigma=noise,b=b,amp=amp,background=mode,swap=int(truth))
                        for name,mask in [('raw',detection),('rejected',~passed),('accepted_detection',detection&passed),('signed_pair',(P[0]<0)&(P[1]>0)),('target',target),('target_validated',target&passed)]:
                            row[name],row[name+'_se']=rate(mask)
                        rows.append(row)
    with open('stress.csv','w') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
    with open('thresholds.json','w') as f:json.dump(thresholds,f,indent=2)
if __name__=='__main__':main()
