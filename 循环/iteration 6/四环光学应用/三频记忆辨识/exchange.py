"""Python 3 + NumPy. Run 'python3 exchange.py' for JSON. Frequency unit J."""
import json
import numpy as np

I2 = np.eye(2)
SEED = 26911
TRIALS = 10000


def scattering(w, linewidth, det, local, coupling=1.0):
    k = np.asarray(linewidth)
    g = np.diag(np.sqrt(k/4))
    B = np.diag(np.asarray(local, complex))
    B[0, 1] = B[1, 0] = coupling
    H = np.block([[B, g], [g, np.diag(np.asarray(det)-0.5j*k)]])
    return I2-1j*np.linalg.inv(w*np.eye(4)-H)[:2, :2]


def moments(data, x):
    """Port rates equal one. Frequency ordering (-x,0,x)."""
    resp = 1j*(data-I2)
    F = np.array([-x,0.,x])[:,None,None]*I2-np.linalg.inv(resp)
    diag = np.diagonal(F, axis1=-2, axis2=-1)
    odd = (diag[...,2,:]-diag[...,0,:])/2
    even = (diag[...,2,:]+diag[...,0,:])/2-diag[...,1,:]
    d = -x*odd/even
    g2 = -odd*(d**2-x*x)/x
    bare = diag[...,1,:]-g2/d
    moment = (odd-even**2/odd)/x
    return d, g2, bare, F[...,1,0,1], moment


def simulate(k, det=(0.,0.), local=(-3j,-1j), coupling=1., x=5., sigma=1e-4):
    rng = np.random.default_rng(SEED)
    clean = np.array([scattering(w,k,det,local,coupling) for w in (-x,0.,x)])
    d,g2,b,j,m = moments(clean,x)
    np.testing.assert_allclose(m,-g2/d**2,atol=1e-12)
    np.testing.assert_allclose(d,-np.array(det)+0.5j*np.array(k),atol=3e-10)
    np.testing.assert_allclose(g2,np.array(k)/4,atol=1e-9)
    np.testing.assert_allclose(b,local,atol=1e-10)
    np.testing.assert_allclose(j,coupling,atol=1e-12)
    # Fourth real frequency withheld from identification.
    w = 0.6*x
    predict = I2-1j*np.linalg.inv(w*I2-np.diag(b+g2/(w+d))-j*np.array([[0,1],[1,0]]))
    np.testing.assert_allclose(predict,scattering(w,k,det,local,coupling),atol=1e-11)
    shape = (TRIALS,3,2,2)
    noisy = clean+sigma*(rng.normal(size=shape)+1j*rng.normal(size=shape))
    d_hat,g2_hat,_,_,moment = moments(noisy,x)
    width = 2*d_hat.imag
    gamma = 2*g2_hat.real/width
    diff = width[:,1]-width[:,0]
    # Nominal resonant EP projection z0=-2.5i, N11=-i, N22=i.
    projection = -10*(moment[:,0]-moment[:,1]).real
    return dict(linewidth=k, x=x, noise_per_quadrature=sigma, det=det,
                linewidth_quantiles=np.quantile(width,[.025,.5,.975],axis=0).tolist(),
                induced_loss_quantiles=np.quantile(gamma,[.025,.5,.975],axis=0).tolist(),
                nominal_projection_quantiles=np.quantile(projection,[.025,.5,.975]).tolist(),
                contrast_quantiles=np.quantile(diff,[.025,.5,.975]).tolist(),
                width_contrast_positive_fraction=float(np.mean(diff>0)),
                nonpositive_width_fraction=float(np.mean(np.any(width<=0,axis=1))))


if __name__ == '__main__':
    base=[simulate(k) for k in ([30,30],[30,60],[60,30])]
    scan=[simulate([30,60],x=x) for x in (2.,8.,15.)]
    drift=simulate([30,60],det=(.22,-.16),local=(.12-3.05j,-.08-.95j),coupling=1.03)
    stress=simulate([30,60],sigma=5e-4)
    print(json.dumps(dict(seed=SEED,trials=TRIALS,base=base,offset_scan=scan,
                          drift=drift,noise_stress=stress),indent=2))
