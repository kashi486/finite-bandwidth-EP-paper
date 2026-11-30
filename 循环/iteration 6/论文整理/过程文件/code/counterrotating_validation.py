"""Illustrative coordinate-coupled auxiliary model; not a device-independent correction.
H = sum Omega_j b_j† b_j + J(a1†a2+h.c.) + sum g_j(a_j+a_j†)(c+c†).
Local Markov damping is held fixed as an explicit model assumption.
"""
import json
from pathlib import Path
import numpy as np
from fbep import common_aux


def discriminant(A,center):
    ev=np.linalg.eigvals(A);slow=ev[np.argsort(abs(ev-center))[:2]]
    return (slow[0]-slow[1])**2


def matrix(r,w0,d=-1.,eta=1.,kind='bdg'):
    A=common_aux(d,eta).full(r);C=np.zeros((3,3));C[:2,2]=np.sqrt(r)/2;C[2,:2]=np.sqrt(r)/2
    if kind=='rwa':return A
    if kind=='static':return A-C@C/(2*w0)
    H=A.real+w0*np.eye(3);loss=np.diag([2+eta,2-eta,r/2])
    return np.block([[A+w0*np.eye(3),C],[-C,-H-1j*loss]])


def restore(r,w0,kind):
    x=np.array([-1-5/r-30.5/r**2,1+.5/r**2]);center=(w0 if kind=='bdg' else 0)-2.5j
    def f(x):
        v=discriminant(matrix(r,w0,*x,kind),center);return np.array([v.real,v.imag])
    for _ in range(15):
        fx=f(x)
        if np.linalg.norm(fx)<1e-8:return x,float(np.linalg.norm(fx))
        h=1e-4;J=np.column_stack([(f(x+h*np.eye(2)[j])-f(x-h*np.eye(2)[j]))/(2*h) for j in range(2)])
        x-=np.linalg.solve(J,fx)
    raise RuntimeError(('EP restoration failed',kind,r,w0,x,f(x)))


def validate():
    rows=[]
    for r in [30.,100.,300.]:
        xr,rr=restore(r,5000,'rwa');xb,rb=restore(r,5000,'bdg');xs,rs=restore(r,5000,'static')
        rows.append({'r':r,'rwa_controls':xr.tolist(),'bdg_controls':xb.tolist(),
            'bdg_minus_rwa_controls':(xb-xr).tolist(),'static_prediction_controls':xs.tolist(),
            'bdg_static_error':float(np.linalg.norm(xb-xs)),'residuals':[rr,rb,rs]})
    errors=[]
    for w0 in [2500.,5000.,10000.]:
        exact=discriminant(matrix(100,w0),w0-2.5j);approx=discriminant(matrix(100,w0,kind='static'),-2.5j)
        errors.append(float(abs(exact-approx)))
    assert errors[1]<.3*errors[0] and errors[2]<.3*errors[1]
    return {'model':__doc__,'omega0_over_J':5000,'rows':rows,'static_discriminant_errors_w0_2500_5000_10000':errors}

if __name__=='__main__':
    out=validate();print(json.dumps(out,indent=2))
    (Path(__file__).resolve().parent.parent/'results/counterrotating_validation.json').write_text(json.dumps(out,indent=2))
