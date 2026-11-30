"""Finite-time quantum output states, with explicit monitored/hidden channel scope.

All rates are in J units. This is a prepared coherent-state ring-down protocol,
not the steady-state coherent-flux QFI theorem. A two-sided Lindblad evolution
computes the *complete environment* root fidelity via a trace norm, with the
terminal system traced out. If phase baths are included, this is an upper bound
for radiative output alone. A separate collision construction traces phase
noise out and retains all radiative time-bin modes. No mean-field closure is used.
The optional counter-rotating Hamiltonian conditions on bare local vacuum jumps;
it does not supply a dressed device-specific bath model.
"""
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb, factorial
import numpy as np


def expm(A):
    """13/13 Pade scaling/squaring (Higham), using NumPy linear solves."""
    A=np.asarray(A,complex);n=len(A);I=np.eye(n,dtype=complex)
    norm=np.linalg.norm(A,1)
    s=max(0,int(np.ceil(np.log2(norm/5.371920351148152)))) if norm else 0
    A=A/(2.**s);A2=A@A;A4=A2@A2;A6=A4@A2
    b=np.array([64764752532480000,32382376266240000,7771770303897600,
        1187353796428800,129060195264000,10559470521600,670442572800,
        33522128640,1323241920,40840800,960960,16380,182,1],float)
    b/=b[0]
    U=A@(A6@(b[13]*A6+b[11]*A4+b[9]*A2)+b[7]*A6+b[5]*A4+b[3]*A2+b[1]*I)
    V=A6@(b[12]*A6+b[10]*A4+b[8]*A2)+b[6]*A6+b[4]*A4+b[2]*A2+b[0]*I
    R=np.linalg.solve(V-U,V+U)
    for _ in range(s):R=R@R
    return R


def two_sided_generator(H1,H2,jumps):
    d=len(H1);I=np.eye(d)
    L=-1j*(np.kron(I,H1)-np.kron(H2.T,I))
    for c in jumps:
        cc=c.conj().T@c
        L+=np.kron(c.conj(),c)-.5*np.kron(I,cc)-.5*np.kron(cc.T,I)
    return L


def environment_qfi(H,E,jumps,rho0,T,steps=(.08,.04,.02)):
    """Output-only QFI from ||X||_1; |tr X| instead retains terminal system."""
    assert abs(np.trace(rho0@rho0)-1)<1e-10,'Initial system state must be pure and parameter independent'
    d=len(H);v=rho0.ravel(order='F')
    X0=(expm(T*two_sided_generator(H,H,jumps))@v).reshape((d,d),order='F')
    base=np.linalg.svd(X0,compute_uv=False).sum();base_joint=abs(np.trace(X0))
    assert max(abs(base-1),abs(base_joint-1))<2e-9
    rows=[]
    for h in steps:
        X=(expm(T*two_sided_generator(H+h*E/2,H-h*E/2,jumps))@v).reshape((d,d),order='F')
        root=np.linalg.svd(X,compute_uv=False).sum();joint=abs(np.trace(X))
        assert root+1e-10>=joint and root<1+2e-9
        rows.append({'step':float(h),'root_fidelity':float(root),'field_QFI':float(8*(base-root)/h**2),
                     'joint_root_overlap':float(joint),'system_plus_field_QFI':float(8*(base_joint-joint)/h**2)})
    xx=np.array(steps)**2
    F=float(np.polyfit(xx,[r['field_QFI'] for r in rows],1)[1])
    G=float(np.polyfit(xx,[r['system_plus_field_QFI'] for r in rows],1)[1])
    assert F>-1e-7 and G+1e-7>=F
    finite_bound=float(4*T*T*np.linalg.norm(E,2)**2)
    assert G<=finite_bound*(1+1e-6)+1e-8
    return {'field_QFI':F,'system_plus_field_QFI':G,'finite_time_joint_QFI_bound':finite_bound,'fidelity_steps':rows,
            'base_trace_error':float(abs(np.trace(X0)-1)),'base_min_eigenvalue':float(np.linalg.eigvalsh((X0+X0.conj().T)/2).min())}


@lru_cache(None)
def basis(modes,cutoff):
    states=[]
    for n in range(cutoff+1):
        for occupied in combinations_with_replacement(range(modes),n):
            v=[0]*modes
            for j in occupied:v[j]+=1
            states.append(tuple(v))
    return tuple(states)


def annihilators(modes,cutoff):
    states=basis(modes,cutoff);idx={v:i for i,v in enumerate(states)};out=[]
    for j in range(modes):
        a=np.zeros((len(states),len(states)),complex)
        for col,v in enumerate(states):
            if v[j]:
                w=list(v);w[j]-=1;a[idx[tuple(w)],col]=np.sqrt(v[j])
        out.append(a)
    return out


def model(cutoff=3,r=30.,K=(0.,0.),phase=(0.,0.),alpha=.3,w0=None,d=-1.,eta=1.):
    aa=annihilators(3,cutoff);nn=[a.conj().T@a for a in aa];dim=len(aa[0]);I=np.eye(dim)
    h=np.array([[d/2,1,np.sqrt(r)/2],[1,-d/2,np.sqrt(r)/2],[np.sqrt(r)/2,np.sqrt(r)/2,0]],complex)
    H=sum(h[i,j]*aa[i].conj().T@aa[j] for i in range(3) for j in range(3))
    for j in range(2):H+=K[j]*nn[j]@(nn[j]-I)/2
    if w0 is not None:
        H+=w0*sum(nn)
        for j in range(2):H+=np.sqrt(r)/2*(aa[j]@aa[2]+aa[j].conj().T@aa[2].conj().T)
    E=(nn[0]-nn[1])/2
    jumps=[np.sqrt(2*(2+eta))*aa[0],np.sqrt(2*(2-eta))*aa[1],np.sqrt(r)*aa[2]]
    jumps.extend(np.sqrt(2*phase[j])*nn[j] for j in range(2) if phase[j])
    psi=np.zeros(dim,complex)
    for i,v in enumerate(basis(3,cutoff)):
        if not any(v[1:]):psi[i]=alpha**v[0]/np.sqrt(factorial(v[0]))
    psi/=np.linalg.norm(psi)
    return H,E,jumps,np.outer(psi,psi.conj()),{'initial_occupation':float(np.vdot(psi,sum(nn)@psi).real),'system_dimension':dim}


def sld_qfi(rho,derivative,tol=1e-11):
    rho=(rho+rho.conj().T)/2;derivative=(derivative+derivative.conj().T)/2
    eig,U=np.linalg.eigh(rho)
    assert eig.min()>-1e-9 and abs(np.trace(rho)-1)<1e-9
    D=U.conj().T@derivative@U;den=eig[:,None]+eig[None,:];mask=den>tol
    F=float(2*np.sum(abs(D[mask])**2/den[mask]).real)
    return {'QFI':F,'min_eigenvalue':float(eig.min()),'trace_error':float(abs(np.trace(rho)-1)),
            'support_threshold':tol,'derivative_trace_error':float(abs(np.trace(derivative)))}


def single_photon_output(kappa,T,N,h):
    dt=T/N;t=(np.arange(N)+.5)*dt
    amp=np.sqrt(1-np.exp(-2*kappa*dt))*np.exp(-kappa*np.arange(N)*dt)
    rho=np.zeros((N+1,N+1),complex);rho[0,0]=np.exp(-2*kappa*T);rho[1:,1:]=np.outer(amp,amp)
    derivative=np.zeros_like(rho);derivative[1:,1:]=-1j*(t[:,None]-t[None,:])*rho[1:,1:]
    return rho,derivative


@lru_cache(None)
def gate_groups(modes,cutoff,subset):
    states=basis(modes,cutoff);idx={v:i for i,v in enumerate(states)}
    outside=[j for j in range(modes) if j not in subset];groups={}
    for v in states:groups.setdefault(tuple(v[j] for j in outside),None)
    output=[]
    for key in groups:
        b=cutoff-sum(key)
        if b==0:continue
        inds=[]
        for local in basis(len(subset),b):
            v=[0]*modes
            for j,x in zip(outside,key):v[j]=x
            for j,x in zip(subset,local):v[j]=x
            inds.append(idx[tuple(v)])
        output.append((np.array(inds),b))
    return tuple(output)


def apply_gate(rho,groups,U):
    for inds,b in groups:rho[inds,:]=U[b]@rho[inds,:]
    for inds,b in groups:rho[:,inds]=rho[:,inds]@U[b].conj().T


def collision_output(N=8,cutoff=2,T=.3,r=10.,K=(0.,0.),phase=(0.,0.),alpha=.3,delta=0.,w0=None):
    """All radiative bins retained, system and phase environments traced out.

    Strang collision discretization; exactly CP at every finite step/cutoff.
    The time-bin and Fock cutoffs must be checked separately. No field first-
    moment replacement is made for phase noise.
    """
    modes=3+3*N;states=basis(modes,cutoff);dim=len(states);idx={v:i for i,v in enumerate(states)};dt=T/N
    H,E,_,_,_=model(cutoff,r,K,phase,alpha,w0);H=H+delta*E
    Us={}
    for b in range(1,cutoff+1):
        d=comb(3+b,b);e,U=np.linalg.eigh(H[:d,:d]);Us[b]=(U*np.exp(-1j*dt*e/2))@U.conj().T
    psi=np.zeros(dim,complex)
    for i,v in enumerate(states):
        if not any(v[1:]):psi[i]=alpha**v[0]/np.sqrt(factorial(v[0]))
    psi/=np.linalg.norm(psi);rho=np.outer(psi,psi.conj())
    ns=np.array([v[:2] for v in states],float)
    phase_factor=np.ones((dim,dim))
    for j in range(2):
        if phase[j]:phase_factor*=np.exp(-phase[j]*dt/2*(ns[:,j,None]-ns[None,:,j])**2)
    pair=annihilators(2,cutoff);generator=pair[0].conj().T@pair[1]-pair[1].conj().T@pair[0]
    loss_gates=[]
    for rate in [3.,1.,r/2]:
        angle=np.arccos(np.exp(-rate*dt));gates={}
        for b in range(1,cutoff+1):
            d=comb(2+b,b);gates[b]=expm(angle*generator[:d,:d])
        loss_gates.append(gates)
    system_groups=gate_groups(modes,cutoff,(0,1,2))
    for k in range(N):
        apply_gate(rho,system_groups,Us);rho*=phase_factor
        for j in range(3):apply_gate(rho,gate_groups(modes,cutoff,(j,3+3*k+j)),loss_gates[j])
        rho*=phase_factor;apply_gate(rho,system_groups,Us)
    field_states=basis(3*N,cutoff);field_index={v:i for i,v in enumerate(field_states)};groups={}
    for i,v in enumerate(states):groups.setdefault(v[:3],[]).append((i,field_index[v[3:]]))
    result=np.zeros((len(field_states),len(field_states)),complex)
    for entries in groups.values():
        si,fi=map(np.array,zip(*entries));result[np.ix_(fi,fi)]+=rho[np.ix_(si,si)]
    assert abs(np.trace(result)-1)<1e-9
    return result



def retain_modes(operator,modes,cutoff,keep):
    """Partial trace in the globally truncated Fock basis; valid for derivatives too."""
    states=basis(modes,cutoff);outside=[j for j in range(modes) if j not in keep]
    reduced=basis(len(keep),cutoff);idx={v:i for i,v in enumerate(reduced)};groups={}
    for i,v in enumerate(states):groups.setdefault(tuple(v[j] for j in outside),[]).append((i,idx[tuple(v[j] for j in keep)]))
    result=np.zeros((len(reduced),len(reduced)),complex)
    for entries in groups.values():
        si,ri=map(np.array,zip(*entries));result[np.ix_(ri,ri)]+=operator[np.ix_(si,si)]
    return result


def loss_channel(operator,modes,cutoff,efficiency):
    """Independent vacuum beam-splitter losses on all retained modes."""
    if not 0<=efficiency<=1:raise ValueError('Efficiency must lie in [0,1]')
    states=basis(modes,cutoff);idx={v:i for i,v in enumerate(states)};result=np.zeros_like(operator)
    for lost in states:
        remaining=basis(modes,cutoff-sum(lost));si=[];ri=[];weights=[]
        for v in remaining:
            initial=tuple(a+b for a,b in zip(v,lost));coefficient=1
            for a,b in zip(initial,lost):coefficient*=comb(a,b)
            weight=np.sqrt(coefficient*efficiency**sum(v)*(1-efficiency)**sum(lost))
            si.append(idx[initial]);ri.append(idx[v]);weights.append(weight)
        weights=np.array(weights)
        result[np.ix_(ri,ri)]+=operator[np.ix_(si,si)]*np.outer(weights,weights)
    return result


def radiative_qfi(N=8,cutoff=2,T=.3,r=10.,K=(0.,0.),phase=(0.,0.),alpha=.3,w0=None,h=.002,tol=1e-11,detector_efficiency=.5):
    args=dict(N=N,cutoff=cutoff,T=T,r=r,K=K,phase=phase,alpha=alpha,w0=w0)
    rho=collision_output(**args);plus=collision_output(**args,delta=h);minus=collision_output(**args,delta=-h)
    derivative=(plus-minus)/(2*h)
    ans=sld_qfi(rho,derivative,tol)
    keep=tuple(range(0,3*N,3))
    port=retain_modes(rho,3*N,cutoff,keep);port_derivative=retain_modes(derivative,3*N,cutoff,keep)
    ans['single_port']=sld_qfi(port,port_derivative,tol)
    detected=loss_channel(port,N,cutoff,detector_efficiency)
    detected_derivative=loss_channel(port_derivative,N,cutoff,detector_efficiency)
    ans['detected_single_port']=sld_qfi(detected,detected_derivative,tol)
    ans['detector_efficiency']=detector_efficiency
    ans['single_port_purity']=float(np.trace(port@port).real)
    assert ans['QFI']+1e-8>=ans['single_port']['QFI']>=ans['detected_single_port']['QFI']-1e-8

    ans.update({'time_bins':N,'total_excitation_cutoff':cutoff,'T':T,'r':r,'K':list(K),'phase':list(phase),
                'alpha':alpha,'w0':w0,'derivative_step':h,'output_dimension':len(rho),'purity':float(np.trace(rho@rho).real)})
    return ans

@lru_cache(None)
def vector_gate_groups(modes,cutoff,subset):
    groups=gate_groups(modes,cutoff,subset);out=[]
    for b in range(1,cutoff+1):
        matching=[indices for indices,budget in groups if budget==b]
        if matching:out.append((np.stack(matching,axis=1),b))
    return tuple(out)


def vector_gate(psi,groups,U):
    for indices,b in groups:psi[indices]=U[b]@psi[indices]


@lru_cache(None)
def pure_port_blocks(N,cutoff):
    modes=3+3*N;keep=tuple(3+3*k for k in range(N));outside=[j for j in range(modes) if j not in keep]
    index={v:i for i,v in enumerate(basis(modes,cutoff))};blocks=[]
    for b in range(cutoff+1):
        columns=[]
        for env in basis(len(outside),cutoff-b):
            if sum(env)!=cutoff-b:continue
            inds=[]
            for local in basis(N,b):
                state=[0]*modes
                for j,n in zip(outside,env):state[j]=n
                for j,n in zip(keep,local):state[j]=n
                inds.append(index[tuple(state)])
            columns.append(inds)
        if columns:blocks.append(np.array(columns).T)
    return tuple(blocks)


def colored_port_qfi(N=4,cutoff=3,T=.3,r=10.,K=(1.,1.),phase=(.1,.2),alpha=.3,w0=None,tau=.1,samples=256,seed=20261129,h=.002,detector_efficiency=.5,tol=1e-11):
    """Unobserved stationary Gaussian OU frequency noise, averaged at state level.

    Covariance: <xi_j(t)xi_j(s)>=(gamma_j/tau)exp(-|t-s|/tau).
    Exact OU block-average covariances are sampled with antithetic trajectories.
    The Hamiltonian uses each block average; time-bin convergence is required.
    Identical trajectories are used at delta=0,+h,-h. QFI is computed only after
    averaging the reduced port density operators, never by averaging their QFIs.
    """
    from drift_validation import ou_block_covariance
    assert samples%2==0 and tau>0
    modes=3+3*N;states=basis(modes,cutoff);dim=len(states);dt=T/N;port_dim=comb(N+cutoff,cutoff)
    H,E,_,_,_=model(cutoff,r,K,(0.,0.),alpha,w0)
    aa=annihilators(3,cutoff);ns=[a.conj().T@a for a in aa]
    psi0=np.zeros(dim,complex)
    for i,v in enumerate(states):
        if not any(v[1:]):psi0[i]=alpha**v[0]/np.sqrt(factorial(v[0]))
    psi0/=np.linalg.norm(psi0)
    rng=np.random.default_rng(seed);z=rng.normal(size=(samples//2,2,N));noise=z@np.linalg.cholesky(ou_block_covariance(N,dt,tau)).T
    noise*=np.sqrt(np.array(phase)/tau)[None,:,None];noise=np.concatenate([noise,-noise],axis=0)
    pair=annihilators(2,cutoff);generator=pair[0].conj().T@pair[1]-pair[1].conj().T@pair[0]
    gates=[]
    for rate in [3.,1.,r/2]:
        angle=np.arccos(np.exp(-rate*dt));gates.append({b:expm(angle*generator[:comb(2+b,b),:comb(2+b,b)]) for b in range(1,cutoff+1)})
    system_groups=vector_gate_groups(modes,cutoff,(0,1,2))
    losses=[[vector_gate_groups(modes,cutoff,(j,3+3*k+j)) for j in range(3)] for k in range(N)]
    blocks=pure_port_blocks(N,cutoff);averages=[]
    for delta in [0.,h,-h]:
        total=np.zeros((port_dim,port_dim),complex)
        for sample in noise:
            psi=psi0.copy()
            for k in range(N):
                HH=H+delta*E+sample[0,k]*ns[0]+sample[1,k]*ns[1];Us={}
                for b in range(1,cutoff+1):
                    d=comb(3+b,b);eig,U=np.linalg.eigh(HH[:d,:d]);Us[b]=(U*np.exp(-1j*dt*eig/2))@U.conj().T
                vector_gate(psi,system_groups,Us)
                for j in range(3):vector_gate(psi,losses[k][j],gates[j])
                vector_gate(psi,system_groups,Us)
            assert abs(np.vdot(psi,psi)-1)<1e-9
            for indices in blocks:
                M=psi[indices];d=len(indices);total[:d,:d]+=M@M.conj().T
        averages.append(total/samples)
    rho,plus,minus=averages;derivative=(plus-minus)/(2*h);out=sld_qfi(rho,derivative,tol)
    detected=loss_channel(rho,N,cutoff,detector_efficiency);det_derivative=loss_channel(derivative,N,cutoff,detector_efficiency)
    out['detected']=sld_qfi(detected,det_derivative,tol)
    assert out['detected']['QFI']<=out['QFI']+1e-8
    out.update({'N':N,'cutoff':cutoff,'T':T,'r':r,'K':list(K),'phase_covariance_gamma':list(phase),'tau':tau,'alpha':alpha,'w0':w0,
       'samples':samples,'antithetic_pairs':samples//2,'seed':seed,'derivative_step':h,'detector_efficiency':detector_efficiency,
       'purity':float(np.trace(rho@rho).real),'scope':'Full reduced single-port mixed output; unobserved classical Gaussian OU phase noise; finite time-bin and total-excitation approximation.'})
    return out
