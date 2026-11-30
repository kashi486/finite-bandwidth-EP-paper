"""Independent four-ring audit. Python 3, NumPy. Angular frequencies in J units."""
import json
import numpy as np
from numpy.polynomial import Polynomial as Poly

UNIT = np.eye(2)
X = 5.
W = np.array([-X, 0., X])
N = 30000

def fields(w, k, bare=(-3j,-1j), det=(0.,0.), J=1.):
    # Explicit two-by-two adjugate; the second auxiliary port is independently loaded.
    u,v = w - np.asarray(bare) - (.25*np.array(k))/(w-np.array(det)+.5j*np.array(k))
    return UNIT - 1j*np.array([[v,J],[J,u]])/(u*v-J**2)

def reconstruct(S, port_error=0.):
    # True external rates = 1. Inferred rate of left port = 1+port_error.
    D = np.diag([np.sqrt(1+port_error), 1.])
    inv_chi = D@np.linalg.inv((S-UNIT)*1j)@D
    F = W[:,None,None]*UNIT-inv_chi
    diag = F.diagonal(axis1=-2,axis2=-1)
    a,b,c = np.moveaxis(diag,-2,0)
    odd = (c-a)/2
    even = (c+a)/2-b
    slopes = (odd-even**2/odd)/X
    return -10*(slopes[...,0]-slopes[...,1]).real, (-X*odd/even).imag*2

def characteristic(k):
    # Exact quartic det(z-H) after clearing both denominators.
    l,r=k
    L,R = Poly([.5j*l,1]),Poly([.5j*r,1])
    return (Poly([3j,1])*L-l/4)*(Poly([1j,1])*R-r/4)-L*R

def clean(k, **kw):return np.array([fields(w,k,**kw) for w in W])

def summarize(a):return np.quantile(a,[.025,.5,.975]).tolist()

def simulate(k, sigma, seed):
    rng=np.random.default_rng(seed)
    S=clean(k)
    shape=(N,)+S.shape
    observed=S+sigma*(rng.normal(size=shape)+1j*rng.normal(size=shape))
    P,width=reconstruct(observed)
    return P,width

if __name__ == '__main__':
    out={}
    for k in [(30,60),(60,30)]:
        roots=sorted(characteristic(k).roots(),key=lambda z: abs(z+2.5j))
        out[str(k)]={'squared_gap':float(((roots[0]-roots[1])**2).real),
                      'P':float(reconstruct(clean(k))[0])}
    q=Poly([2j,1])*Poly([15j,1])-30/4
    np.testing.assert_allclose(characteristic((30,30)).coef,(q*q).coef)
    static=clean((30,30),bare=(.36-3.15j,-.22-.88j),J=1.13)
    out['static_null_P']=float(reconstruct(static)[0])
    out['calibration_null_P']={str(e):float(reconstruct(clean((30,30)),e)[0]) for e in [-.02,-.01,-.001,0,.001,.01,.02]}
    spec=clean((30,60),det=(.22,-.16))
    np.testing.assert_allclose(reconstruct(spec)[1],[30,60],atol=1e-9)
    t0=fields(0,(30,60))[0,0]
    grid=np.linspace(-5,5,1001)
    out['t0']=float(t0.real)
    out['field_contrast']=float(max(abs(fields(w,(30,60))[0,0]-fields(w,(60,30))[0,0]) for w in grid))
    for i,sigma in enumerate([1e-4,5e-4]):
        # Independent training null, test null, left-long, right-long.
        train,_=simulate((30,30),sigma,882+10*i)
        cutoff=np.quantile(abs(train),.95)
        res={'cutoff':float(cutoff)}
        for j,k in enumerate([(30,30),(30,60),(60,30)]):
            P,w=simulate(k,sigma,883+10*i+j)
            sign=np.sign(1/k[1]-1/k[0])
            res[str(k)]={'range':summarize(P),'outside_null':float(np.mean(abs(P)>cutoff)),
                         'correct_sign_outside_null':float(np.mean(P*sign>cutoff)),
                         'correct_width_order':float(np.mean((w[:,0]-w[:,1])*sign>0)),
                         'nonphysical':float(np.mean(np.any(w<=0,axis=1)))}
        out[str(sigma)]=res
    print(json.dumps(out,indent=2))
