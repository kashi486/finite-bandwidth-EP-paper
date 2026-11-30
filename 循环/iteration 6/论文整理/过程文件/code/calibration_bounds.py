"""Round 5: a no-dark-mode response bound and E1 calibration identifiability.

Rates and controls are in J units; flux is one. M supplied to response_constants
must be a certified upper bound on sup_real_w ||(w-A0)^-1||, not a grid maximum.
The singular-loss example has the analytic certificate M=1+sqrt(2).
Finite frequency grids below check the analytic bound but do not prove a supremum.
Calibration errors describe the squared splitting alone, not a full spectrum.
"""
from pathlib import Path
import json
import numpy as np
from fbep import Model, common_aux, sx


def response_constants(model, M):
    if not np.isfinite(M) or M <= 0:
        raise ValueError('A finite positive certified resolvent bound M is required')
    a=4*np.linalg.norm(model.V,2)**2/np.min(model.rho)**2
    b=1+np.linalg.norm(model.A0,2)*M
    return {'M':float(M),'a':float(a),'b':float(b),'r0':float(2*a*b),
            'C':float(2*a*b*M),'K':float(2*M)}


def qfi(model,r,w):
    """Vacuum coherent-probe QFI rates for local port 1, E=diag(1/2,-1/2)."""
    X=np.linalg.inv(w*np.eye(2)-model.A0) if np.isinf(r) else np.linalg.inv(w*np.eye(2)-model.B-model.Sigma(w,r))
    k=-model.B[0,0].imag
    E=np.diag([.5,-.5]);v=np.sqrt(2*k)*E@X[:,0]
    F=8*np.vdot(v,-(X-X.conj().T)/(2j)@v).real
    Fp=16*k*k*abs((X@E@X)[0,0])**2
    return float(F),float(Fp)


def squared_split(d,eta,r):
    model=common_aux(d,eta)
    if np.isinf(r):
        return np.trace(model.A0)**2-4*np.linalg.det(model.A0)
    eig=np.linalg.eigvals(model.full(r))
    eig=eig[np.argsort(abs(eig+2.5j))[:2]]
    return (eig[0]-eig[1])**2


def control_jacobian(r,d=-1.,eta=1.,step=1e-5):
    cols=[]
    for dd,de in [(step,0),(0,step)]:
        v=(squared_split(d+dd,eta+de,r)-squared_split(d-dd,eta-de,r))/(2*step)
        cols.append([v.real,v.imag])
    return np.array(cols).T


def joint_jacobian(r):
    eps=1/r;h=eps*1e-4
    v=(squared_split(-1,1,1/(eps+h))-squared_split(-1,1,1/(eps-h)))/(2*h)
    return np.column_stack([control_jacobian(r),[v.real,v.imag]])


def calibration_rms(covariance,r):
    """Leading zero-mean RMS discriminant contamination / |(-10-20i)/r|."""
    J=np.array([[-2.,-8.],[-4.,4.]])
    return float(np.sqrt(np.trace(J@covariance@J.T))/abs((-10-20j)/r))


def match_split(target,r,initial):
    controls=np.array(initial,dtype=float)
    for _ in range(15):
        diff=squared_split(*controls,r)-target
        if abs(diff)<1e-11: return controls
        J=control_jacobian(r,*controls)
        controls-=np.linalg.solve(J,[diff.real,diff.imag])
    raise RuntimeError('Local splitting-matching iteration did not converge')


def discriminant_error_bound(A,delta_A):
    N=A-np.trace(A)*np.eye(2)/2
    e=np.linalg.norm(delta_A,'fro')
    return float(4*np.linalg.norm(N,'fro')*e+2*e*e)


def main():
    model=Model(sx-1j*np.diag([1,0]),[[1/np.sqrt(2)],[0]],[1],name='singular-loss EP')
    M=1+np.sqrt(2);c=response_constants(model,M)
    grid=np.r_[np.linspace(-30,30,1201),-np.geomspace(31,1e6,80),np.geomspace(31,1e6,80)]
    scans=[]
    for r in [30.,100.,300.,1000.]:
        maxdiff=maxFdiff=maxPdiff=0.
        for w in grid:
            X0=np.linalg.inv(w*np.eye(2)-model.A0)
            X=np.linalg.inv(w*np.eye(2)-model.B-model.Sigma(w,r))
            assert np.linalg.norm(X0,2)<=M+1e-12
            maxdiff=max(maxdiff,np.linalg.norm(X-X0,2))
            F,Fp=qfi(model,r,w);Fi,Fpi=qfi(model,np.inf,w)
            maxFdiff=max(maxFdiff,abs(F-Fi));maxPdiff=max(maxPdiff,abs(Fp-Fpi))
        assert r>=c['r0'] and maxdiff<=c['C']/r
        assert maxFdiff<=48*.25*c['K']**2*c['C']/r
        assert maxPdiff<=64*.25*c['K']**3*c['C']/r
        scans.append({'r':r,'r_times_grid_max_response_error':float(r*maxdiff),
                      'r_times_grid_max_QFI_error':float(r*maxFdiff),
                      'r_times_grid_max_port_FI_error':float(r*maxPdiff),
                      'largest_full_pole_imaginary_part':float(np.linalg.eigvals(model.full(r)).imag.max())})
    calibration=[]
    for r in [30.,100.,300.,1000.]:
        J=joint_jacobian(r)
        mimic=np.linalg.solve(J[:,:2],J[:,2])
        calibration.append({'r':r,'joint_jacobian':J.tolist(),'rank':int(np.linalg.matrix_rank(J,tol=1e-6)),
                            'equivalent_control_shift_per_epsilon':mimic.tolist(),
                            'normalized_null_direction':[-float(mimic[0]),-float(mimic[1]),1.],
                            '10pct_leading_sigma_d_if_eta_known':.5/r,
                            '10pct_leading_sigma_eta_if_d_known':.25/r,
                            '10pct_local_exact_sigma_d_if_eta_known':float(.1*abs(squared_split(-1,1,r))/np.linalg.norm(J[:,0])),
                            '10pct_local_exact_sigma_eta_if_d_known':float(.1*abs(squared_split(-1,1,r))/np.linalg.norm(J[:,1]))})
    target=squared_split(-1,1,100)
    controls=match_split(target,110,[-1,1])
    output={'assumptions':'Linear passive RWA, real positive P; vacuum coherent probe for QFI; squared splitting only for calibration.',
            'singular_loss_example':{'certified_constants':c,'scans':scans,
                'supremum_certificate':'||chi_inf(w)||=(sqrt(w^2+2)+1)/(w^2+1), decreasing with |w|; M=1+sqrt(2).'},
            'E1_calibration':calibration,'finite_r_matching_example':{'reference_r':100,'new_r':110,'new_controls':controls.tolist(),
                'target_split_squared':[float(target.real),float(target.imag)],'residual':float(abs(squared_split(*controls,110)-target))},
            'limitations':'Grids check bounds; no device drift data, total photon budget, colored-noise or nonlinear QFI, global identifiability, or new Lean verification.'}
    path=Path(__file__).resolve().parents[1]/'results/calibration_bounds.json'
    path.write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps(output,indent=2))


if __name__=='__main__': main()
