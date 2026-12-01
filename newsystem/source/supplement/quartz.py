"""Reproduce the paper from its component values. Run with Python 3, NumPy and Matplotlib."""
from pathlib import Path
import json
import os
import numpy as np
from numpy.polynomial import Polynomial as P

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent
os.environ.setdefault("MPLCONFIGDIR", str(SOURCE / "build" / "mpl-cache"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Frequencies and envelope rates below are in cycles/s, impedances in ohms.
FS, FC = 10e6, 10e6 + 1800
LM, RM, C0 = 0.009, 12., 6.3e-12
CM = 1 / ((2*np.pi*FS)**2 * LM)
J, GAMMA, PORT = 180., 360., 50.
K1, K2 = 1820., 1100.
WIDTHS = np.array([6200., 14200.])
TONES = np.array([-720., 0., 720.])
I2 = np.eye(2)

def crystal(offset, shift=0., c0=C0):
    f = FC + np.asarray(offset)
    s = -2j*np.pi*f
    # Factored reactance avoids subtracting two large impedances near resonance.
    zm = RM - 2j*np.pi*LM*(f-FS-shift)*(f+FS+shift)/f
    return zm/(1+s*c0*zm)

XT = -crystal(0).imag

def diagonal(offset, shift=0., c0=C0):
    return crystal(offset, shift, c0) + 1j*XT*FC/(FC+offset)

H = -(diagonal(0.25)-diagonal(-0.25)).imag / 0.5  # ohms/Hz
RSTAR = diagonal(0).real

def settings(widths):
    widths = np.asarray(widths)
    couplings = np.array([np.sqrt(GAMMA*widths[0])/2, J, np.sqrt(GAMMA*widths[1])/2])
    losses = np.array([widths[0], K1, K2, widths[1]])*H/2-RSTAR
    return couplings, losses  # Includes the two matched readout terminations.

def impedances(offset, widths, shift=0., extra=0.):
    couplings, losses = settings(widths)
    dc = np.array([diagonal(offset), diagonal(offset,shift), diagonal(offset), diagonal(offset)])
    dc += losses
    dc[1] += extra
    link = -1j*H*couplings*FC/(FC+offset)
    bare = np.array([[dc[1], link[1]], [link[1], dc[2]]])
    loaded = bare-np.diag(link[[0,2]]**2/dc[[0,3]])
    return loaded, bare

def scattering(z):
    return I2-2*PORT*np.linalg.inv(z)

def measured(tones, widths, shift=0., extra=0.):
    pairs = [impedances(x,widths,shift,extra) for x in tones]
    return np.array([[scattering(z) for z in pair] for pair in pairs])

def impedance_from_waves(s):
    return 2*PORT*np.linalg.inv(I2-s)

def coordinate(x):
    return 1j*(diagonal(x)-diagonal(0))/H

def moment(u, y):
    # Works on nonuniform complex nodes with an arbitrary constant background.
    l = (y[...,1]-y[...,0])/(u[1]-u[0])
    r = (y[...,2]-y[...,1])/(u[2]-u[1])
    d = (u[2]*r-u[0]*l)/(l-r)
    return l*(u[0]+d)*(u[1]+d)/d**2

def read_moments(waves, scale_on=(1.,1.), scale_off=(1.,1.), tones=TONES):
    z = impedance_from_waves(waves).diagonal(axis1=-2,axis2=-1)
    bare, loaded = z[...,1,:]*scale_off, z[...,0,:]*scale_on
    y = -1j*(loaded-bare)/H*((FC+tones)/FC)[:,None]**2
    return moment(coordinate(tones),np.swapaxes(y,-1,-2))

def envelope_roots(widths):
    g, _ = settings(widths)
    m = np.diag(-.5j*np.array([widths[0],K1,K2,widths[1]]))
    return np.linalg.eigvals(m + np.diag(g,1)+np.diag(g,-1))

def circuit_roots(links, losses, shifts, trim_change=0., *, lm=LM, c0=C0, xt=XT, rm=RM):
    # Polynomial determinant in the scaled offset v=(f-FC)/1000.
    # Multiplication of each row by its own BVD denominator gives polynomials.
    frequency = P([FC,1000.])
    s = -2j*np.pi*frequency
    diag, denom = [], []
    lm, c0, xt, rm = [np.broadcast_to(value, (4,)) for value in (lm, c0, xt, rm)]
    for i, res in enumerate(losses):
        fs = FS + shifts[i]
        cm = 1/((2*np.pi*fs)**2*lm[i])
        n = (fs-frequency)*(fs+frequency)/fs**2 + rm[i]*s*cm
        cap = cm + c0[i]*n
        denom.append(cap)
        diag.append(n + (res*s + 2*np.pi*FC*(xt[i] + (trim_change if i == 1 else 0.)))*cap)
    prev, curr = P([1.]), diag[0]
    for i in range(1,4):
        edge = (2*np.pi*FC*links[i-1])**2*denom[i-1]*denom[i]
        prev,curr = curr,diag[i]*curr-edge*prev
    all_roots = 1000*curr.roots()
    return sorted(all_roots,key=abs)[:4]

def exact_roots(widths, shift=0., extra=0., trim_change=0.):
    g, losses = settings(widths)
    losses[1] += extra
    return circuit_roots(H*g, losses, [0.,shift,0.,0.], trim_change)

def branch_pole(width):
    # Complex Newton iteration on the isolated loaded crystal impedance.
    z = -.5j*width
    res = H*width/2-RSTAR
    for _ in range(15):
        slope=(diagonal(z+.1)-diagonal(z-.1))/.2
        z-=(diagonal(z)+res)/slope
    assert abs(diagonal(z)+res)<2e-8
    return z

def coalescence_trim():
    # Fixed trim of the first inner mesh at the equal-width reference.
    w=[9000.,9000.]
    def residual(v):
        z=v[0]+1j*v[1]
        def det(x):
            loaded,_=impedances(x,w)
            loaded[0,0]+=v[2]+1j*v[3]*FC/(FC+x)
            return np.linalg.det(loaded)
        slope=(det(z+.05)-det(z-.05))/.1
        return np.array([det(z).real,det(z).imag,slope.real,slope.imag])
    v=np.array([30.,-975.,0.,0.])
    steps=np.array([.05,.05,1e-4,1e-4])
    for _ in range(12):
        jac=np.column_stack([(residual(v+b)-residual(v-b))/(2*b[i])
                             for i,b in enumerate(np.diag(steps))])
        v-=np.linalg.solve(jac,residual(v))
    assert np.max(np.abs(residual(v)))<1e-6
    return v

def survey_fit(widths, rng):
    # Independent complex sweep. Fit 4 resistances, 3 link reactances,
    # and 4 bare crystal offsets, with neither matched loss nor an EP imposed.
    freq=np.linspace(-8000.,8000.,82)
    g,r=settings(widths)
    nominal=np.r_[r,H*g,np.zeros(4)]
    def response(p):
        dc=np.stack([diagonal(freq,df)+rr for df,rr in zip(p[7:],p[:4])],axis=-1)
        t=-1j*FC/(FC+freq[:,None])*p[4:7]
        z=np.zeros((len(freq),2,2),complex)
        z[:,0,0]=dc[:,1]-t[:,0]**2/dc[:,0]
        z[:,1,1]=dc[:,2]-t[:,2]**2/dc[:,3]
        z[:,0,1]=z[:,1,0]=t[:,1]
        s=scattering(z)
        return s[:,[0,1,0],[0,1,1]]
    def vec(s):
        return np.r_[s.real.ravel(),s.imag.ravel()]
    step=np.diag(np.r_[np.full(7,.001),np.full(4,.05)])
    def jacobian(fn,p):
        return np.column_stack([(fn(p+b)-fn(p-b))/(2*b[i])
                                for i,b in enumerate(step)])
    clean=response(nominal)
    target=vec(clean+quadnoise(rng,clean.shape,1e-4))
    p=nominal+np.r_[np.ones(7),np.full(4,5.)]
    for _ in range(6):
        jac=jacobian(lambda x:vec(response(x)),p)
        p+=np.linalg.lstsq(jac,target-vec(response(p)),rcond=None)[0]
    def fitted_gap(p):
        z=gap(circuit_roots(p[4:7],p[:4],p[7:]))
        return np.array([z.real,z.imag])
    transfer=jacobian(fitted_gap,p)@np.linalg.pinv(jac)
    return dict(fitted_Hz2=fitted_gap(p).tolist(),
                quadrature_sd_Hz2=(1e-4*np.linalg.norm(transfer,axis=1)).tolist(),
                residual_rms=float(np.sqrt(np.mean((target-vec(response(p)))**2))))

def slow(roots):
    return np.array(sorted(roots,key=lambda z: -z.imag)[:2])

def gap(roots):
    return np.diff(slow(roots))[0]**2

def components(widths):
    g,r = settings(widths)
    x = H*g
    trim = XT-(np.r_[0.,x]+np.r_[x,0.])
    assert min(trim)>0 and min(r[1:3]-PORT)>0
    return dict(link_pF=(1e12/(2*np.pi*FC*x)).tolist(),
                trim_pF=(1e12/(2*np.pi*FC*trim)).tolist(),
                external_resistors_ohm=(r-[0,PORT,PORT,0]).tolist())

def four_tone(x,y):
    slopes = np.diff(y)/np.diff(x)
    curvature = np.diff(slopes)/(x[2:]-x[:-2])
    d=(x[-1]*curvature[1]-x[0]*curvature[0])/(curvature[0]-curvature[1])
    q=curvature[0]*np.prod(x[:3]+d)
    scale=1-slopes[0]-q/np.prod(x[:2]+d)
    return scale,-q/(scale*d*d)

def four_crystal(x,y):
    # A coarse isolated linewidth selects the local solution in experiment.
    # Here the nearly constant link factor supplies an interpolation starting value.
    u=coordinate(x)
    factor=(FC/(FC+x))**2
    first=np.diff(y)/np.diff(u)
    second=np.diff(first)/(u[2:]-u[:-2])
    d=(u[-1]*second[1]-u[0]*second[0])/(second[0]-second[1])
    def basis(pole):
        return np.column_stack([u,np.ones(4),factor/(u+pole)])
    for _ in range(5):
        a=basis(d)
        coef=np.linalg.solve(a[:3],y[:3])
        jac=np.column_stack([a,-coef[2]*factor/(u+d)**2])
        d+=np.linalg.solve(jac,y-a@coef)[3]
    a=basis(d)
    slope,_,residue=np.linalg.lstsq(a,y,rcond=None)[0]
    scale=1-slope
    return scale,-residue/(scale*d*d)

def diagram():
    from matplotlib.patches import Rectangle
    fig,ax=plt.subplots(figsize=(7.05,1.72),layout='constrained')
    def wire(x,y,**kw):
        ax.plot(x,y,color=kw.pop('color','#344453'),lw=1.1,**kw)
    def cap(x,y,vertical=False):
        if vertical:
            for dy in [-.045,.045]: wire([x-.105,x+.105],[y+dy,y+dy])
        else:
            for dx in [-.035,.035]: wire([x+dx,x+dx],[y-.11,y+.11])
    for i,lab in enumerate(['L','1','2','R']):
        start=i*2
        ax.text(start+1,1.47,{'L':'Left auxiliary','R':'Right auxiliary','1':'Inner 1','2':'Inner 2'}[lab],
                ha='center',fontsize=9)
        wire([start,start+.20],[1,1])
        ax.add_patch(Rectangle((start+.20,.90),.39,.20,edgecolor='#236892',facecolor='#e4eff3'))
        ax.text(start+.395,1.01,'Q'+lab,ha='center',va='center',fontsize=7)
        wire([start+.59,start+.74],[1,1])
        ax.add_patch(Rectangle((start+.74,.93),.30,.14,edgecolor='#344453',facecolor='white'))
        ax.text(start+.89,1.20,'$R_{'+lab+'}$',ha='center',fontsize=8)
        wire([start+1.04,start+1.24-.035],[1,1])
        cap(start+1.24,1)
        ax.text(start+1.24,.75,'$C_t$',ha='center',fontsize=8)
        if lab in ('1','2'):
            wire([start+1.275,start+1.52],[1,1])
            wire([start+1.83,start+2],[1,1])
            ax.scatter([start+1.52,start+1.83],[1,1],s=11,facecolors='white',edgecolors='#ad572c',zorder=3)
            ax.text(start+1.68,1.21,'Port '+lab,ha='center',fontsize=7,color='#864527')
        else:
            wire([start+1.275,start+2],[1,1])
    for i,label in enumerate(['$C_L$','$C_J$','$C_R$'],1):
        x=2*i
        wire([x,x],[0,.36]); cap(x,.405,True); wire([x,x],[.45,1])
        ax.text(x+.15,.405,label,va='center',fontsize=8)
        ax.scatter([x],[1],s=7,color='#344453')
    wire([0,0,8,8],[1,0,0,1])
    ax.set(xlim=(-.08,8.08),ylim=(-.08,1.58))
    ax.axis('off')
    fig.savefig(SOURCE/'quartz-ladder.pdf')
    plt.close(fig)

def quadnoise(rng,shape,sigma):
    return sigma*(rng.normal(size=shape)+1j*rng.normal(size=shape))

def ablate_electrodes(widths, parallel_cap):
    """Change the physical electrode C, then rematch the same nominal rates."""
    trim=-crystal(0,c0=parallel_cap).imag
    def diag(x):
        return crystal(x,c0=parallel_cap)+1j*trim*FC/(FC+x)
    h_local=-(diag(.25)-diag(-.25)).imag/.5
    reactance=diag(TONES)-diag(0)
    factor=(FC/(FC+TONES))**2
    raw=[]
    for k,w in zip([K1,K2],widths):
        zbare=reactance+h_local*k/2
        returned=(h_local**2*GAMMA*w/4)*factor/(reactance+h_local*w/2)
        y=TONES-1j*(zbare+returned)/h_local
        raw.append(float(moment(TONES,y).real))
    return raw

def joint_checks(widths):
    """Endpoint trials, without interpreting their range as a confidence interval."""
    from itertools import product
    contrasts, real_gaps, imaginary_gaps=[],[],[]
    for df, resistance in product([-1.,1.],[-.5,.5]):
        z=gap(exact_roots(widths,shift=df,extra=resistance))
        real_gaps.append(z.real)
        imaginary_gaps.append(z.imag)
        # The reference precedes the temperature shift. The resistor error is static.
        on=measured(TONES,widths,df,resistance)[:,0]
        off=measured(TONES,widths,extra=resistance)[:,1]
        for scale,leak in product([.998,1.002],[-1e-4,1e-4]):
            # Residual cross coupling is placed in both reciprocal on traces.
            disturbed=on.copy()
            disturbed[:,0,1]+=1j*leak
            disturbed[:,1,0]+=1j*leak
            m=read_moments(np.stack([disturbed,off],axis=1),[scale,1.])
            contrasts.append(float((m[0]-m[1]).real))
    return {key:[min(vals),max(vals)] for key,vals in
            [('contrast',contrasts),('real_gap_Hz2',real_gaps),('imag_gap_Hz2',imaginary_gaps)]}

def tone_scan():
    # Propagate quadrature noise through both inversions using their simple-pole form.
    rows=[]
    for x in np.arange(60.,1501.,20.):
        tones=np.array([-x,0.,x])
        waves=measured(tones,WIDTHS)
        loaded=impedance_from_waves(waves[:,0]).diagonal(axis1=-2,axis2=-1)
        raw=moment(tones,(tones[:,None]-1j*loaded/H).T).real
        corrected=read_moments(waves,tones=tones).real
        np.testing.assert_allclose(corrected,GAMMA/WIDTHS,atol=1e-9)
        # One positive and negative step for each independent real noise coordinate.
        n=waves.size
        directions=np.eye(n).reshape((n,)+waves.shape)
        perturb=1e-7*np.concatenate([directions,1j*directions])
        plus=read_moments(waves+perturb,tones=tones).real
        minus=read_moments(waves-perturb,tones=tones).real
        dc=(plus-minus)@np.array([1.,-1.])/(2e-7)
        rows.append([x,*raw,*corrected,1e-4*np.linalg.norm(dc)])
    data=np.array(rows)
    np.savetxt(HERE/'tone-scan.csv',data,delimiter=',',comments='',
               header='spacing_Hz,raw_n,raw_b,corrected_n,corrected_b,sd_contrast')
    fig,(ax,bx)=plt.subplots(1,2,figsize=(7.05,2.55),layout='constrained')
    for i,color,branch in [(1,'#236892','Narrow'),(2,'#ad572c','Broad')]:
        ax.plot(data[:,0],data[:,i],color=color,label=branch+', raw')
        ax.plot(data[:,0],data[:,i+2],color=color,ls='--',label=branch+', corrected')
    ax.axhline(0,color='.6',lw=.65)
    ax.set(xlabel='Tone spacing (Hz)',ylabel='Inferred energy ratio',title='(a) Effect of electrode capacitance')
    ax.legend(fontsize=7,loc='lower left',ncol=2)
    bx.semilogy(data[:,0],data[:,5],color='#236892')
    bx.axvline(720,color='.5',ls=':',lw=.9)
    bx.set(xlabel='Tone spacing (Hz)',ylabel='Standard deviation of contrast',
           title='(b) Corrected three-tone estimate')
    fig.savefig(SOURCE/'quartz-tones.pdf')
    plt.close(fig)
    crossing=np.flatnonzero(data[:-1,2]*data[1:,2]<0)[0]
    return dict(raw_broad_zero_bracket_Hz=data[crossing:crossing+2,0].tolist(),
                contrast_sd_at_60_720_1500=data[[0,33,-1],5].tolist())

def main():
    rng=np.random.default_rng(190312)
    result=dict(fs_Hz=FS,carrier_Hz=FC,Cm_fF=CM*1e15,H_ohm_per_Hz=H,
                Xt_ohm=XT,Rstar_ohm=RSTAR,components_A=components(WIDTHS))
    freq=np.linspace(-2600,2600,521)
    spectra=[]
    for name,w in [('A',WIDTHS),('B',WIDTHS[::-1])]:
        modes=exact_roots(w)
        for z in modes:
            # Independent verification in the unmultiplied rational impedance.
            assert abs(np.linalg.det(impedances(z,w)[0]))<0.001
            assert z.imag<0
        waves=measured(TONES,w)
        moments=read_moments(waves)
        np.testing.assert_allclose(moments,GAMMA/w,atol=3e-10)
        true_contrast = (moments[0] - moments[1]).real
        noisy=waves+quadnoise(rng,(4000,)+waves.shape,1e-4)
        samples=read_moments(noisy).real
        noisy_c=samples[:,0]-samples[:,1]
        uncorrected=TONES[:,None]-1j*impedance_from_waves(waves[:,0]).diagonal(axis1=-2,axis2=-1)/H
        o=(uncorrected[2]-uncorrected[0])/2
        e=(uncorrected[2]+uncorrected[0])/2-uncorrected[1]
        raw=(o-e**2/o)/TONES[2]
        four_x=np.array([-1440.,-480.,480.,1440.])
        q=GAMMA*w[0]/4
        y=(1-1.007)*four_x+1.007*(-.5j*K1+q/(four_x+.5j*w[0]))
        scale,m4=four_tone(four_x,y)
        np.testing.assert_allclose([scale,m4],[1.007,GAMMA/w[0]],atol=1e-10)
        def pair(z): return [float(np.real(z)),float(np.imag(z))]
        def contrast(data):
            m=read_moments(data)
            return (m[0]-m[1]).real
        datum=dict(roots_Hz=[pair(z) for z in slow(modes)],
                   full_gap_Hz2=pair(gap(modes)),envelope_gap_Hz2=pair(gap(envelope_roots(w))),
                   lead_Hz2=-4*J*((K1+K2)/4+GAMMA/2)*true_contrast,
                   corrected_M=[pair(z) for z in moments],raw_M=[pair(z) for z in raw],
                   sigma_C=np.std(noisy_c,ddof=1),mean_C=np.mean(noisy_c),
                   quantiles_C=np.quantile(noisy_c,[0.025,0.975]).tolist(),
                   differential_scale_C=(np.array([1.,-1.])@read_moments(waves,[1.002,1.],[1.,1.])).real,
                   drift_1Hz_gap=pair(gap(exact_roots(w,shift=1.))),
                   extra_half_ohm_gap=pair(gap(exact_roots(w,extra=.5))),
                   unmatched_ref_1Hz_C=contrast(np.stack([measured(TONES,w,1.)[:,0],waves[:,1]],axis=1)))
        check_x=np.array([-3600.,-1200.,1200.,3600.])
        check_waves=measured(check_x,w)[:,0]
        def fit_four(data,port):
            z=impedance_from_waves(data)[:,port,port]
            y=coordinate(check_x)-1j*1.007*z/H
            return four_crystal(check_x,y)
        tests=[]
        for port in [0,1]:
            s4,m4=fit_four(check_waves,port)
            np.testing.assert_allclose([s4,m4],[1.007,GAMMA/w[port]],atol=1e-9)
            # Linear propagation of independent noise on all four S entries.
            sens=[]
            for index in np.ndindex(check_waves.shape):
                for direction in [1.,1j]:
                    err=np.zeros_like(check_waves)
                    err[index]=1e-7*direction
                    plus=np.real(fit_four(check_waves+err,port))
                    minus=np.real(fit_four(check_waves-err,port))
                    sens.append((plus-minus)/2e-7)
            tests.append(dict(scale=s4.real,M=m4.real,
                              sd_scale_M=(1e-4*np.linalg.norm(sens,axis=0)).tolist()))
        datum['four_tone']=tests
        result[name]=datum
        spec=measured(freq,w)[:,0]
        assert np.max(np.linalg.svd(spec,compute_uv=False))<1+1e-12
        np.testing.assert_allclose(spec[:,0,1],spec[:,1,0],atol=1e-13)
        spectra.append(spec)
    np.testing.assert_allclose(spectra[0][260],spectra[1][260],atol=1e-13)
    delta=np.abs(spectra[0]-spectra[1])
    result['max_exchange_abs_S']=[float(delta[:,i,j].max()) for i,j in [(0,0),(1,1),(0,1)]]
    equal_gap=gap(exact_roots([9000.,9000.]))
    result['equal_width_gap_Hz2']=[equal_gap.real,equal_gap.imag]
    trim=coalescence_trim()
    result['reference_trim_Hz_ohm']=trim.tolist()
    for name,w in [('A',WIDTHS),('B',WIDTHS[::-1])]:
        result[name]['survey']=survey_fit(w,rng)
        result[name]['zero_C0_raw_M']=ablate_electrodes(w,0.)
        result[name]['joint_checks']=joint_checks(w)
        adjusted=gap(exact_roots(w,extra=trim[2],trim_change=trim[3]))
        result[name]['trimmed_gap_Hz2']=[adjusted.real,adjusted.imag]
    result['isolated_aux_poles_Hz']=[[z.real,z.imag] for z in map(branch_pole,WIDTHS)]
    assert result['A']['full_gap_Hz2'][0]<0<result['B']['full_gap_Hz2'][0]
    plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    result['tone_scan']=tone_scan()
    (HERE/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    columns=[freq]
    names=['offset_Hz']
    for state,wave in zip('AB',spectra):
        for i,j in [(0,0),(1,1),(1,0)]:
            columns.extend([wave[:,i,j].real,wave[:,i,j].imag])
            names.extend([f'{state}_S{i+1}{j+1}_{q}' for q in ['re','im']])
    np.savetxt(HERE/'spectra.csv',np.column_stack(columns),delimiter=',',
               header=','.join(names),comments='')
    fig,(ax,bx)=plt.subplots(1,2,figsize=(7.05,2.7),layout='constrained')
    for name,w,color,marker in [('A',WIDTHS,'#236892','o'),('B',WIDTHS[::-1],'#ad572c','s')]:
        p=slow(exact_roots(w))
        ax.plot(p.real,-p.imag,marker=marker,color=color,label=f'{name}, crystal circuit')
        p=slow(envelope_roots(w))
        ax.scatter(p.real,-p.imag,marker=marker,s=64,facecolors='none',edgecolors=color,linestyle=':',label=f'{name}, envelope')
    ax.set(xlabel='Frequency offset (Hz)',ylabel='Amplitude decay rate / $2\\pi$ (Hz)',title='(a) Slow poles')
    ax.legend(fontsize=7,loc='best')
    for (i,j),style,color in zip([(0,0),(1,1),(0,1)],['-','--','-.'],['#236892','#ad572c','#477967']):
        bx.plot(freq/1000,delta[:,i,j],style,color=color,label=f'$S_{{{i+1}{j+1}}}$')
    bx.set(xlabel='Drive offset (kHz)',ylabel='Magnitude of exchange difference',title='(b) Two-port response')
    bx.legend(fontsize=8)
    fig.savefig(SOURCE/'quartz-response.pdf')
    diagram()
    plt.close(fig)

if __name__ == '__main__':
    main()
