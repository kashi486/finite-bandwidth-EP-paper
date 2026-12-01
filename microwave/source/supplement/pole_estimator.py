"""Shared poles, independent complex residues. No EP condition or fixed gap sign."""
import numpy as np


def basis(w, p):
    center, gap_squared, fast1, fast2 = p
    u = w-center
    denom = u*u-gap_squared/4
    return np.stack([np.ones_like(w),1/denom,u/denom,1/(w-fast1),1/(w-fast2)],axis=-1)


def project(w, y, p):
    a = basis(w,p)
    coeff = np.linalg.lstsq(a,y,rcond=None)[0]
    return a@coeff-y


def fit(w,y):
    # The two slow roots are represented by their center and squared gap,
    # which remains regular when the two roots coincide.
    p = np.array([-1.3j,0.,-4.5j,-12j],complex)
    def packed(v):
        return np.r_[v.real.ravel(),v.imag.ravel()]
    for _ in range(65):
        r = packed(project(w,y,p))
        steps = 1e-5*np.maximum(1.,abs(p))
        jac = []
        for factor in (1,1j):
            for i in range(4):
                h = np.zeros(4,complex)
                h[i] = factor*steps[i]
                jac.append((packed(project(w,y,p+h))-r)/steps[i])
        step = np.linalg.lstsq(np.array(jac).T,-r,rcond=None)[0]
        step = step[:4]+1j*step[4:]
        for count in range(16):
            new = p+step*2.**(-count)
            err = packed(project(w,y,new))
            if err@err < r@r:
                break
        else:
            return p, np.sqrt(np.mean(r**2)), np.max(abs(step)/np.maximum(1.,abs(p)))<1e-3
        if r@r-err@err < 1e-10*(r@r):
            return new, np.sqrt(np.mean(err**2)), True
        p = new
    return p, np.sqrt(np.mean(r**2)), False
