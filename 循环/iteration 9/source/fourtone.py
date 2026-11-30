"""Reproduce four-tone results and figures. Requires NumPy and Matplotlib."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from audit import fields, characteristic, reconstruct, clean
from pathlib import Path

def recover(tones, S, scale):
    I = np.eye(2)
    W = np.diag(np.sqrt(scale))
    Z = tones[:,None,None]*I - W @ np.linalg.inv(1j*(S-I)) @ W
    f = Z.diagonal(axis1=-2,axis2=-1)
    v = np.diff(f, axis=-2)/np.diff(tones)[:,None]
    curvature = np.diff(v,axis=-2)/(tones[2:]-tones[:-2])[:,None]
    a,b = curvature[...,0,:],curvature[...,1,:]
    d = (tones[-1]*b-tones[0]*a)/(a-b)
    q = a*np.prod(d[...,None,:]+tones[:3,None],axis=-2)
    slope = v[...,0,:]+q/((tones[0]+d)*(tones[1]+d))
    rate_scale = 1-slope
    return -q/(rate_scale*d**2), d, rate_scale

def test():
    tones=np.array([-16.,-5.,5.,16.])
    rows=[]
    for i,k in enumerate(((30,30),(30,60),(60,30))):
        scale=[.98,1.01]
        S=np.array([fields(w,k) for w in tones])
        m,d,s=recover(tones,S,scale)
        np.testing.assert_allclose(m,1/np.array(k),atol=1e-10)
        np.testing.assert_allclose(s,scale,atol=1e-10)
        det=np.array([.22,-.16])
        shifted=np.array([fields(w,k,bare=(.36-3.15j,-.22-.88j),det=det,J=1.13) for w in tones])
        mp,dp,sp=recover(tones,shifted,scale)
        np.testing.assert_allclose(dp,-det+.5j*np.array(k),atol=1e-8)
        np.testing.assert_allclose(mp,-np.array(k)/4/dp**2,atol=1e-10)
        for n,sigma in enumerate([1e-5,1e-4,5e-4]):
            rng=np.random.default_rng(14011+3*i+n)
            shape=(10000,4,2,2)
            noisy=S+sigma*(rng.normal(size=shape)+1j*rng.normal(size=shape))
            est,_,_=recover(tones,noisy,scale)
            P=-10*(est[...,0]-est[...,1]).real
            rows.append([k,sigma,*np.quantile(P,[.025,.5,.975])])
    print(json.dumps(rows,indent=2))

def figures():
    plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    fig,ax=plt.subplots(1,2,figsize=(7.0,2.6),layout='constrained')
    for k,col,label in [((30,30),'0.35','equal'),((30,60),'#127080','left longer'),((60,30),'#b04b20','right longer')]:
        z=sorted(characteristic(k).roots(),key=lambda v:abs(v+2.5j))[:2]
        ax[0].scatter(np.real(z),np.imag(z),s=32,color=col,label=label)
    ax[0].set(xlabel='Re z / J',ylabel='Im z / J',title='(a) Slow poles')
    ax[0].legend(fontsize=7,loc='upper left')
    omega=np.linspace(-5,5,401)
    diff=[abs((fields(w,(30,60))-fields(w,(60,30)))[0,0]) for w in omega]
    ax[1].plot(omega,np.array(diff)*1000,color='#127080')
    ax[1].set(xlabel='Probe offset / J',ylabel='Field difference (× 0.001)',title='(b) Through port')
    fig.savefig('poles.pdf');plt.close(fig)
    fig,ax=plt.subplots(figsize=(3.4,2.45),layout='constrained')
    err=np.linspace(-.02,.02,121)
    ax.plot(100*err,[reconstruct(clean((30,30)),e)[0] for e in err],color='#127080',label='Three tones')
    ax.axhline(0,ls='--',color='0.25',label='True null')
    ax.axhline(-1/6,ls=':',color='#b04b20',label='Target signal')
    ax.set(xlabel='Left port rate error (%)',ylabel='Inferred P',title='Equal-memory control')
    ax.legend(fontsize=7);fig.savefig('bias.pdf');plt.close(fig)
if __name__=='__main__':
    test()
    figures()
