"""Specified-model validity checks for counter-rotation, Kerr response and dephasing.
All frequencies/rates are in J units. Quantum checks use a total-excitation cutoff,
not a factorized mean-field closure; stationarity, positivity and cutoff convergence
are checked explicitly. The non-RWA bath is a fixed local-damping model only.
"""
import itertools
import json
from pathlib import Path
import numpy as np
from fbep import common_aux
from counterrotating_validation import matrix as cr_matrix


def annihilators(modes,cutoff):
    states=sorted((x for x in itertools.product(range(cutoff+1),repeat=modes) if sum(x)<=cutoff),key=lambda x:(sum(x),x))
    index={x:i for i,x in enumerate(states)};ops=[]
    for j in range(modes):
        a=np.zeros((len(states),len(states)),complex)
        for col,x in enumerate(states):
            if x[j]:
                y=list(x);y[j]-=1;a[index[tuple(y)],col]=np.sqrt(x[j])
        ops.append(a)
    return ops


def stationary(H,jumps):
    d=len(H);I=np.eye(d)
    L=-1j*(np.kron(I,H)-np.kron(H.T,I))
    for c in jumps:
        cdc=c.conj().T@c
        L+=np.kron(c.conj(),c)-.5*np.kron(I,cdc)-.5*np.kron(cdc.T,I)
    M=L.copy();M[0]=I.ravel(order='F');rhs=np.zeros(d*d,complex);rhs[0]=1
    rho=np.linalg.solve(M,rhs).reshape((d,d),order='F')
    herm_error=float(np.linalg.norm(rho-rho.conj().T));rho=(rho+rho.conj().T)/2
    trace_error=float(abs(np.trace(rho)-1));residual=float(np.linalg.norm(L@rho.ravel(order='F')))
    minimum=float(np.linalg.eigvalsh(rho)[0])
    assert max(herm_error,trace_error,residual)<1e-8 and minimum>-1e-9
    return rho,{'dimension':d,'trace_error':trace_error,'stationary_residual':residual,'min_eigenvalue':minimum}


def single_mode(K,f,kappa,phi,thermal,cutoff):
    a=annihilators(1,cutoff)[0];n=a.conj().T@a
    H=K/2*n@(n-np.eye(len(n)))+1j*f*(a.conj().T-a)
    jumps=[np.sqrt(2*kappa*(thermal+1))*a]
    if thermal:jumps.append(np.sqrt(2*kappa*thermal)*a.conj().T)
    if phi:jumps.append(np.sqrt(2*phi)*n)
    rho,checks=stationary(H,jumps)
    return {'alpha':np.trace(a@rho),'n':float(np.trace(n@rho).real),'checks':checks}


def three_mode(r,f,K,phi,cutoff):
    model=common_aux();A=model.full(r);h=(A+A.conj().T)/2
    aa=annihilators(3,cutoff);nn=[a.conj().T@a for a in aa];d=len(aa[0])
    H=sum(h[i,j]*(aa[i].conj().T@aa[j]) for i in range(3) for j in range(3))
    for j in range(2):H+=K[j]/2*nn[j]@(nn[j]-np.eye(d))
    H+=1j*f*(aa[0].conj().T-aa[0])
    jumps=[np.sqrt(2*rate)*a for rate,a in zip([3.,1.,r/2],aa)]
    jumps.extend(np.sqrt(2*phi[j])*nn[j] for j in range(2) if phi[j])
    rho,checks=stationary(H,jumps)
    alpha=np.array([np.trace(a@rho) for a in aa]);occ=np.array([np.trace(n@rho).real for n in nn])
    effective=A-1j*np.diag([*phi,0.]);linear=-1j*np.linalg.solve(effective,np.array([f,0.,0.]))
    return {'alpha':alpha,'occupation':occ,'relative_mean_error':float(np.linalg.norm(alpha-linear)/np.linalg.norm(linear)),
        'checks':checks}


def counterrotating_check(r,w0,Z=10.):
    A=common_aux().full(r);C=np.zeros((3,3));C[:2,2]=np.sqrt(r)/2;C[2,:2]=np.sqrt(r)/2
    a=Z+np.linalg.norm(A,2);assert a<2*w0
    bound=np.linalg.norm(C,2)**2*a/(2*w0*(2*w0-a))
    BdG=cr_matrix(r,w0);As=A-C@C/(2*w0);errs=[];response=[];inverse_bounds=[]
    for w in np.linspace(-Z,Z,201):
        z=w0+w;negative=np.linalg.inv((2*w0+w)*np.eye(3)+A.conj())
        remainder=-C@negative@C+C@C/(2*w0)
        errs.append(np.linalg.norm(remainder,2))
        G=np.linalg.inv(z*np.eye(6)-BdG)[:3,:3]
        Gs=np.linalg.inv(w*np.eye(3)-As)
        response.append(np.linalg.norm(G-Gs,2))
        inverse_bounds.append(np.linalg.norm(G,2)*np.linalg.norm(remainder,2)*np.linalg.norm(Gs,2))
    assert max(errs)<=bound*(1+1e-10)
    assert max(response)<=max(inverse_bounds)*(1+1e-6)+1e-11
    dmin=min(3.,1.,r/2);assert bound<dmin
    uniform_response_bound=bound/(dmin*(dmin-bound))
    assert max(response)<=uniform_response_bound*(1+1e-10)
    return {'r':r,'omega0_over_J':w0,'band_halfwidth_J':Z,'remainder_bound':float(bound),
        'max_remainder_norm':float(max(errs)),'max_response_error':float(max(response)),'uniform_band_response_bound':float(uniform_response_bound),
        'max_pole_imaginary_part':float(np.max(np.linalg.eigvals(BdG).imag))}


def colored_phase_envelope(t,kappa,gamma,tau):
    # Covariance of frequency noise: (gamma/tau) exp(-|t|/tau).
    return np.exp(-kappa*t-gamma*(t-tau*(-np.expm1(-t/tau))))


def serial(x):
    if isinstance(x,np.ndarray):return serial(x.tolist())
    if isinstance(x,complex):return [float(x.real),float(x.imag)]
    if isinstance(x,dict):return {k:serial(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [serial(v) for v in x]
    return x


def validate():
    out={}
    out['counterrotation']=[counterrotating_check(r,5000) for r in [30.,100.,300.]]
    phase=single_mode(0,.2,1,.3,0,12)
    phase['incoherent_population']=phase['n']-abs(phase['alpha'])**2
    phase['incoherent_over_coherent']=phase['incoherent_population']/abs(phase['alpha'])**2
    np.testing.assert_allclose(phase['incoherent_over_coherent'],.3,atol=1e-8)
    out['dephasing_single_mode']=phase
    rows=[]
    for phi in [[0.,0.],[.1,.2]]:
        for f in [.03,.1,.3]:
            q=three_mode(30.,f,[1.,1.],phi,3)
            rows.append({'drive_f_over_J':f,'K_over_J':[1.,1.],'phase_rates_over_J':phi,**q})
            print('Kerr/phase',f,phi,q['relative_mean_error'],flush=True)
    # The closed first-moment prediction with K=0 must remain accurate with phase noise.
    q=three_mode(30.,.1,[0.,0.],[.1,.2],3)
    assert q['relative_mean_error']<1e-7
    out['dephasing_three_mode_linear_check']=q
    # Check the strongest driven vacuum case at a higher cutoff.
    comparisons=[]
    for phi in [[0.,0.],[.1,.2]]:
        q3=next(x for x in rows if x['drive_f_over_J']==.3 and x['phase_rates_over_J']==phi)
        q4=three_mode(30.,.3,[1.,1.],phi,4)
        deviation=float(np.linalg.norm(q3['alpha']-q4['alpha'])/np.linalg.norm(q4['alpha']))
        assert deviation<2e-6
        comparisons.append({'phase_rates':phi,'relative_cutoff_3_to_4_difference':deviation,'cutoff4_checks':q4['checks']})
    negative=[]
    for phi in [[0.,0.],[.1,.2]]:
        q3=three_mode(30.,.3,[-1.,-1.],phi,3)
        q4=three_mode(30.,.3,[-1.,-1.],phi,4)
        dev=float(np.linalg.norm(q3['alpha']-q4['alpha'])/np.linalg.norm(q4['alpha']))
        assert dev<1e-6
        negative.append({'phase_rates':phi,'relative_mean_error':q4['relative_mean_error'],
                         'relative_cutoff_difference':dev,'cutoff4_checks':q4['checks']})
    out['negative_Kerr_checks']=negative
    out['driven_three_mode']=rows;out['cutoff_convergence']=comparisons
    for phi in [[0.,0.],[.1,.2]]:
        a=[x for x in rows if x['phase_rates_over_J']==phi]
        ratio=a[0]['relative_mean_error']/a[1]['relative_mean_error']
        assert abs(ratio/(.03/.1)**2-1)<.03
    thermal=[]
    for f in [.001,.0005]:
        q=single_mode(1,f,1,0,.2,14)
        thermal.append({'f':f,'alpha_over_f':q['alpha']/f,'n':q['n'],'checks':q['checks']})
    assert abs(thermal[0]['alpha_over_f']-thermal[1]['alpha_over_f'])<1e-5
    assert abs(thermal[0]['alpha_over_f']-1)>.05
    higher=single_mode(1.,.0005,1.,0.,.2,18)
    deviation=abs(higher['alpha']/.0005-thermal[-1]['alpha_over_f'])
    assert deviation<1e-8
    out['thermal_cutoff14_to_18_susceptibility_difference']=float(deviation)
    out['thermal_Kerr_weak_probe']=thermal
    times=np.linspace(0,4.,1001)
    colored=[]
    for tau in [.01,.1,1.]:
        exact=colored_phase_envelope(times,1.,.2,tau)
        white=np.exp(-1.2*times)
        relative=float(np.max(abs(exact/white-1)))
        assert relative<=np.expm1(.2*tau)*(1+1e-12)
        colored.append({'gamma':.2,'tau':tau,'max_relative_white_model_error':relative,
                        'free_mode_error_bound':float(np.expm1(.2*tau))})
    out['colored_phase_free_mode']=colored
    return serial(out)

if __name__=='__main__':
    out=validate()
    (Path(__file__).resolve().parent.parent/'results/physical_effects.json').write_text(json.dumps(out,indent=2))
    print('Physical-effects model checks passed.')
