"""Parameterized calibration with shot noise and block-averaged OU control drift.

No device data are used. The observable is a calibrated complex reflection
spectrum at interleaved tones. This is classical GLS information, not QFI.
The local covariance is frozen at nominal parameters; controls have unknown
constant offsets fitted jointly with epsilon. Zero-mean drift amplitudes and
correlation times are assumed known. The base benchmark calibrates gain, phase and detector efficiency; optional
columns fit constant gain, phase and reservoir-loss-scale offsets. Integration times and incident photon counts are linked explicitly.
"""
from pathlib import Path
import json
import numpy as np
from fbep import common_aux


def ou_block_covariance(N,T,tau):
    """Unit-variance OU process, averaged over consecutive nonoverlapping blocks."""
    if min(T,tau)<=0:raise ValueError('Positive integration and correlation times required')
    x=T/tau;lag=abs(np.arange(N)[:,None]-np.arange(N)[None,:])
    diag=1-x/3+x*x/12-x**3/60+x**4/360 if x<1e-3 else 2*(x+np.expm1(-x))/x**2
    K=(-np.expm1(-x)/x)**2*np.exp(-np.maximum(lag-1,0)*x)
    K[lag==0]=diag
    return K


def reflection(eps,d,eta,w,reservoir_scale=1.):
    m=common_aux(d,eta)
    Sigma=-1j*m.S if eps==0 else m.Sigma(w,1/eps)
    X=np.linalg.inv(w*np.eye(2)-m.B-reservoir_scale*Sigma)
    return 1-2j*(2+eta)*X[0,0]


def means(parameters,frequencies):
    values=np.array([reflection(*parameters,w) for w in frequencies])
    return np.column_stack([values.real,values.imag]).ravel()


def design(parameters,frequencies):
    parameters=np.array(parameters,float);cols=[]
    for j,h in enumerate([max(parameters[0]*1e-3,1e-6),1e-5,1e-5]):
        p=parameters.copy();m=parameters.copy();p[j]+=h;m[j]-=h
        cols.append((means(p,frequencies)-means(m,frequencies))/(2*h))
    return np.column_stack(cols)


def experiment(photons=1e5,flux=.01,efficiency=.5,sigma_d=.005,sigma_eta=.0025,tau=1e7,N=60,fit_gain_phase=False,sigma_gain=0.,sigma_phase=0.,fit_reservoir_scale=False,sigma_reservoir_scale=0.):
    assert N%3==0
    frequencies=np.tile([-2.,0.,2.],N//3);parameters=np.array([.01,-1.,1.]);J=design(parameters,frequencies)
    T=photons/flux;read_variance=1/(2*efficiency*photons)
    averaged=ou_block_covariance(N,T,tau)
    pair_cov=np.kron(averaged,np.ones((2,2)))
    covariance=read_variance*np.eye(2*N)
    covariance+=sigma_d**2*pair_cov*np.outer(J[:,1],J[:,1])
    covariance+=sigma_eta**2*pair_cov*np.outer(J[:,2],J[:,2])
    mean=means(parameters,frequencies);phase_column=np.column_stack([-mean[1::2],mean[::2]]).ravel()
    covariance+=sigma_gain**2*pair_cov*np.outer(mean,mean)
    covariance+=sigma_phase**2*pair_cov*np.outer(phase_column,phase_column)
    if fit_gain_phase:J=np.column_stack([J,mean,phase_column])
    hh=1e-5;scale_derivative=np.array([(reflection(*parameters,w,reservoir_scale=1+hh)-reflection(*parameters,w,reservoir_scale=1-hh))/(2*hh) for w in frequencies])
    scale_column=np.column_stack([scale_derivative.real,scale_derivative.imag]).ravel()
    covariance+=sigma_reservoir_scale**2*pair_cov*np.outer(scale_column,scale_column)
    if fit_reservoir_scale:J=np.column_stack([J,scale_column])


    chol=np.linalg.cholesky(covariance);WJ=np.linalg.solve(chol,J)
    _,s,Vh=np.linalg.svd(WJ,full_matrices=False)
    assert s.min()>1e-8
    cov_est=(Vh.T/s**2)@Vh
    weights=np.linalg.solve(WJ.T@WJ,WJ.T)@np.linalg.inv(chol)
    info=WJ.T@WJ
    effective=info[0,0]-info[0,1:]@np.linalg.solve(info[1:,1:],info[1:,0])
    assert effective>0
    output={'r':100.,'N_tone_integrations':N,'tones_J':[-2.,0.,2.],'photons_per_integration':float(photons),
        'total_incident_photons':float(N*photons),'flux_per_J':flux,'detector_efficiency':efficiency,
        'integration_time_J':float(T),'total_time_J':float(N*T),'total_time_seconds_if_J_over_2pi_1MHz':float(N*T/(2*np.pi*1e6)),
        'assumed_sigma_d':sigma_d,'assumed_sigma_eta':sigma_eta,'assumed_OU_tau_J':tau,
        'read_quadrature_std':float(np.sqrt(read_variance)),'averaged_drift_variance_factor':float(averaged[0,0]),
        'whitened_design_rank':int(np.linalg.matrix_rank(WJ)),'fit_constant_gain_and_phase':fit_gain_phase,
        'assumed_sigma_gain':sigma_gain,'assumed_sigma_phase_rad':sigma_phase,
        'fit_constant_reservoir_loss_scale':fit_reservoir_scale,'assumed_sigma_reservoir_scale':sigma_reservoir_scale,'whitened_design_condition':float(s.max()/s.min()),
        'epsilon_std':float(np.sqrt(cov_est[0,0])),'epsilon_relative_std':float(np.sqrt(cov_est[0,0]))/.01,
        'effective_epsilon_information':float(effective)}
    return output,J,covariance,weights


def validate():
    rows=[]
    for photons in [1e3,1e4,1e5,1e6]:
        for tau in [1e3,1e5,1e7,1e9]:
            rows.append(experiment(photons=photons,tau=tau)[0])
    for sigma in [.001,.005,.02]:
        for tau in [1e5,1e7,1e9]:
            rows.append(experiment(photons=1e5,tau=tau,sigma_d=sigma,sigma_eta=sigma/2)[0])
    row,J,K,W=experiment(photons=1e6,tau=1e7)
    rng=np.random.default_rng(20261129)
    noise=np.linalg.cholesky(K)@rng.normal(size=(len(K),4000));est=W@noise
    rms=np.sqrt(np.mean(est[0]**2))
    assert .94<rms/row['epsilon_std']<1.06
    frequencies=np.tile([-2.,0.,2.],20);nominal=np.array([.01,-1.,1.]);y0=means(nominal,frequencies)
    nonlinear=[]
    for shift in [np.array([0.,.005,0.]),np.array([0.,0.,.0025]),np.array([.001,.005,.0025])]:
        deviation=means(nominal+shift,frequencies)-y0;inferred=W@deviation
        nonlinear.append({'true_shift':shift.tolist(),'noiseless_local_GLS_shift':inferred.tolist(),
             'epsilon_bias_over_nominal_epsilon':float((inferred[0]-shift[0])/.01),
             'relative_linearization_remainder':float(np.linalg.norm(deviation-J@shift)/np.linalg.norm(deviation))})
    # Single-frequency complex Delta cannot estimate epsilon and two controls.
    split_J=np.array([[-10.,-2.,-8.],[-20.,-4.,4.]])
    assert np.linalg.matrix_rank(split_J)==2
    null=np.array([1.,-5.,0.]);assert np.linalg.norm(split_J@null)==0
    out={'scope':'Parameterized local Gaussian heterodyne model; no measured device data and no claim of full experimental certification.',
         'scans':rows,'Monte_Carlo':{'trials':4000,'seed':20261129,'configuration':row,'empirical_epsilon_std':float(rms),
                    'empirical_over_predicted':float(rms/row['epsilon_std'])},
         'nonlinear_response_checks':nonlinear,
         'gain_and_phase_nuisance_checks':[experiment(photons=1e6,tau=tt,fit_gain_phase=True,sigma_gain=sg,sigma_phase=sp)[0]
              for sg,sp in [(0.,0.),(.005,.01)] for tt in [1e5,1e7,1e9]],
         'reservoir_scale_checks':[experiment(photons=1e6,tau=1e7,fit_gain_phase=True,fit_reservoir_scale=True,sigma_reservoir_scale=ss)[0] for ss in [0.,.005]],
         'limitations':'Gain and phase are nominally calibrated in the three-parameter benchmark; extra cases fit their constant offsets and assume explicit OU gain/phase noise. Nonstationary drift, an incorrect OU prior, other device parameters, Kerr and phase-bath quantum noise are not included in this classical drift validation.'}
    path=Path(__file__).resolve().parents[1]/'results/drift_validation.json';path.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'example':row,'Monte_Carlo_ratio':out['Monte_Carlo']['empirical_over_predicted'],'nonlinear':nonlinear},indent=2))
    return out

if __name__=='__main__':validate()
