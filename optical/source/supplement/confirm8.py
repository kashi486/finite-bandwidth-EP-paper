"""Independent confirmation for the designated exchange amplitude, in J units."""
import json
import numpy as np
from round8 import sample,rate
from verify import model


def ringdown(k,b,phase):
    H=model(*k)
    V=np.diag(b*np.exp(1j*phase))
    whole=np.block([[H,V],[V.conj().T,H]])
    # High-accuracy short-step matrix exponential from its Taylor series.
    dt=.07
    U=term=np.eye(8,dtype=complex)
    for j in range(1,38):
        term=term@(-1j*dt*whole)/j
        U=U+term
    state=np.eye(8)[:,:2]
    signal=[]
    for _ in range(26):
        signal.append(state[:2].copy())
        state=U@state
    def hankel(shift):
        return np.block([[signal[i+j+shift] for j in range(12)] for i in range(12)])
    left,s,right=np.linalg.svd(hankel(0),full_matrices=False)
    pencil=left[:,:8].conj().T@hankel(1)@right[:8].conj().T/s[:8]
    z=1j*np.log(np.linalg.eigvals(pencil))/dt
    def metric(poles):
        slow=np.array(sorted(poles,key=lambda t:abs(t+2.5j))[:4])
        return 4*np.mean((slow-slow.mean())**2).real
    return metric(z), metric(np.linalg.eigvals(whole)),s[7]/s[0]


if __name__=='__main__':
    thresholds=json.load(open('thresholds.json'))
    rows=[]
    for i,w in enumerate([np.array([-5.,0,5]),np.array([-16.,-5,5,16])]):
        tol=next(t['residual'] for t in thresholds if t['sigma']==1e-4 and t['tones']==len(w))
        for truth in (False,True):
            D,R,p=sample(w,1e-4,.05,.0003,truth,'redrawn',983411+2*i+int(truth),n=1024,reps=4)
            mask=(p[0]<-1/12)&(p[1]>1/12)
            if not truth:mask|=(p[0]>1/12)&(p[1]<-1/12)
            accepted=mask&(R<=tol)
            freq,se=rate(accepted)
            rows.append(dict(tones=len(w),swap=truth,count=int(accepted.sum()),n=accepted.size,rate=freq,device_se=se))
    unchanged=[]
    for i,w in enumerate([np.array([-5.,0,5]),np.array([-16.,-5,5,16])]):
        tol=next(t['residual'] for t in thresholds if t['sigma']==1e-4 and t['tones']==len(w))
        for j,k in enumerate([(30,60),(60,30)]):
            _,residual,p=sample(w,1e-4,.05,.0003,False,'redrawn',1583411+2*i+j,n=1024,reps=4,null_pair=k)
            opposite=((p[0]<-1/12)&(p[1]>1/12))|((p[1]<-1/12)&(p[0]>1/12))
            accepted=opposite&(residual<=tol)
            freq,se=rate(accepted)
            unchanged.append(dict(tones=len(w),k=k,count=int(accepted.sum()),n=accepted.size,rate=freq,device_se=se))
    data=[]
    rng=np.random.default_rng(98112)
    for k in [(30,30),(30,60),(60,30)]:
        y=np.array([ringdown(k,.05,rng.uniform(0,2*np.pi,4)) for _ in range(64)])
        data.append(dict(k=k,quartet_range=[float(y[:,0].min()),float(y[:,0].max())],median_s8_s1=float(np.median(y[:,2])),max_metric_error=float(abs(y[:,0]-y[:,1]).max())))
    print(json.dumps(dict(confirm=rows,unchanged=unchanged,ringdown=data),indent=2))
