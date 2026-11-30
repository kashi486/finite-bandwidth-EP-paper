"""Mixed single-port output QFI under unobserved stationary OU phase noise.
The state is averaged before the QFI. This is a finite discretization and
Monte Carlo validation, not a universal colored-noise bound or device data.
"""
from pathlib import Path
import json,time
import output_qfi as q


def validate():
    path=Path(__file__).resolve().parents[1]/'results/colored_output_qfi.json'
    rows=[]
    configs=[]
    for N,M in [(4,1024),(8,512),(8,2048),(16,1024)]:configs.append(dict(N=N,cutoff=3,T=.3,tau=.1,samples=M))
    configs.append(dict(N=4,cutoff=4,T=.3,tau=.1,samples=1024))
    for N,M in [(4,1024),(8,512),(8,2048),(16,1024)]:configs.append(dict(N=N,cutoff=3,T=.05,tau=.02,w0=50.,samples=M))
    configs.append(dict(N=4,cutoff=4,T=.05,tau=.02,w0=50.,samples=1024))
    for h,tol in [(.001,1e-11),(.002,1e-10),(.002,1e-12)]:configs.append(dict(N=4,cutoff=3,T=.05,tau=.02,w0=50.,samples=1024,h=h,tol=tol))
    for cfg in configs:
        start=time.monotonic();row=q.colored_port_qfi(**cfg);rows.append(row)
        path.write_text(json.dumps({'assumptions':'Independent classical stationary Gaussian OU frequencies; covariance gamma_j/tau * exp(-abs(t-s)/tau); alpha=.3, r=10, K=(1,1); unobserved noise, terminal system and other ports traced out; fixed bare vacuum amplitude jumps.',
            'rows':rows,'limitations':'Monte Carlo state approximation, finite bins and total-excitation cap; no hardware spectrum or general colored-noise/steady-state theorem.'},indent=2)+'\n')
        print(cfg,'QFI',row['QFI'],'detected',row['detected']['QFI'],'seconds',time.monotonic()-start,flush=True)

if __name__=='__main__':validate()
