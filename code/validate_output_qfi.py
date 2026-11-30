"""Run and archive round-six quantum output-state checks (NumPy only).

Largest explicit output matrix: 2925 squared complex entries. Allow roughly
1 GB of RAM for temporary arrays. Results are checkpointed after each case.
The collision cases are finite time-bin approximations, not a uniform theorem.
"""
from pathlib import Path
import json,time
import numpy as np
import output_qfi as q


def validate():
    path=Path(__file__).resolve().parents[1]/'results/output_qfi.json'
    out={'protocol':'Parameter-independent prepared coherent amplitude alpha=0.3 in system mode 1; other modes vacuum; no subsequent drive. The finite-cutoff state is normalized.',
      'scope':'Fixed local vacuum amplitude jumps, independent white phase jumps. Terminal system and unmonitored phase environment are traced for the explicit amplitude/port output. Non-RWA results assume bare fixed local jumps, not a dressed device model.',
      'environment':[],'amplitude_output':[],'numerical_sensitivity':[]}
    def save():path.write_text(json.dumps(out,indent=2)+'\n')
    def env(label,C,T,**params):
        H,E,j,rho,initial=q.model(cutoff=C,r=10,**params)
        steps=[.2,.1,.05] if T<.1 else [.08,.04,.02]
        result=q.environment_qfi(H,E,j,rho,T,steps)
        row={'label':label,'cutoff':C,'T':T,'r':10.,'parameters':params,**initial,**result}
        out['environment'].append(row);save();print('Environment',label,C,result['field_QFI'],flush=True)
        return row
    base=env('linear',3,.3)
    env('Kerr',3,.3,K=(1.,1.))
    env('phase',3,.3,phase=(.1,.2))
    both=env('Kerr+phase',3,.3,K=(1.,1.),phase=(.1,.2))
    env('Kerr+phase',4,.3,K=(1.,1.),phase=(.1,.2))
    env('all_w500',3,.3,K=(1.,1.),phase=(.1,.2),w0=500.)
    env('all_w5000',3,.3,K=(1.,1.),phase=(.1,.2),w0=5000.)
    env('all_w5000',4,.3,K=(1.,1.),phase=(.1,.2),w0=5000.)
    cr=env('all_w50_short',3,.05,K=(1.,1.),phase=(.1,.2),w0=50.)
    env('all_w50_short',4,.05,K=(1.,1.),phase=(.1,.2),w0=50.)
    configs=[]
    for N in [4,8,16]:configs.append(dict(N=N,cutoff=2,T=.3,K=(1.,1.),phase=(.1,.2)))
    for N in [2,4,8]:configs.append(dict(N=N,cutoff=3,T=.3,K=(1.,1.),phase=(.1,.2)))
    configs.append(dict(N=4,cutoff=4,T=.3,K=(1.,1.),phase=(.1,.2)))
    for N in [2,4,8]:configs.append(dict(N=N,cutoff=3,T=.05,w0=50.,K=(1.,1.),phase=(.1,.2)))
    configs.append(dict(N=4,cutoff=4,T=.05,w0=50.,K=(1.,1.),phase=(.1,.2)))
    for cfg in configs:
        start=time.monotonic();row=q.radiative_qfi(**cfg)
        upper=both['field_QFI'] if cfg.get('w0') is None else cr['field_QFI']
        assert row['QFI']<upper*1.01
        out['amplitude_output'].append(row);save()
        print('Amplitude output',cfg,'QFI',row['QFI'],'port',row['single_port']['QFI'],'detected',row['detected_single_port']['QFI'],'seconds',time.monotonic()-start,flush=True)
    # Derivative and support-threshold checks use the same state construction.
    for h,tol in [(.001,1e-11),(.002,1e-10),(.002,1e-12)]:
        row=q.radiative_qfi(N=4,cutoff=3,K=(1.,1.),phase=(.1,.2),h=h,tol=tol)
        out['numerical_sensitivity'].append(row);save()
    for h,tol in [(.001,1e-11),(.002,1e-10),(.002,1e-12)]:
        row=q.radiative_qfi(N=4,cutoff=3,T=.05,w0=50.,K=(1.,1.),phase=(.1,.2),h=h,tol=tol)
        out['numerical_sensitivity'].append(row);save()
    # Independent, closed-form single-photon field-only benchmark.
    k=.7;T=.9;a=np.array([[0,1],[0,0]],complex);n=a.conj().T@a
    photon=q.environment_qfi(np.zeros((2,2)),n,[np.sqrt(2*k)*a],np.diag([0.,1.]),T,[.04,.02,.01])
    rate=2*k;P=1-np.exp(-rate*T);m1=(1-np.exp(-rate*T)*(1+rate*T))/rate;m2=2*(1-np.exp(-rate*T)*(1+rate*T+(rate*T)**2/2))/rate**2
    exact=4*(m2-m1*m1/P);assert abs(photon['field_QFI']-exact)<1e-7
    out['single_photon_benchmark']={'exact_field_QFI':float(exact),**photon}
    out['limitations']='Finite-time prepared-state protocol; no universal nonlinear/non-RWA/dephasing steady-state QFI rate, no dressed bath model, no colored phase bath, no hardware drift data or global numerical error certificate.'
    save();return out

if __name__=='__main__':validate()
