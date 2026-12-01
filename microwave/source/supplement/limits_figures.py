"""Draw the proposed chip and figures for the measurement limits from CSV tables."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from figures import A,B,GOLD,INK

OUT = Path(__file__).resolve().parent


def table(name):
    return np.genfromtxt(OUT/(name+'.csv'),delimiter=',',names=True,dtype=None,encoding='utf-8')


def chip():
    fig, ax = plt.subplots(figsize=(7,2.3),layout='constrained')
    ax.set(xlim=(0,10),ylim=(-1.55,1.75))
    ax.axis('off')
    def line(x,y,style='-',color=INK):
        ax.plot(x,y,style,color=color,lw=1)
    def label(x,y,s):
        ax.text(x,y,s,ha='center',va='center',fontsize=8)
    for x,name in zip([1.35,3.75,6.25,8.65],['$c_L$','$a_1$','$a_2$','$c_R$']):
        ax.add_patch(Rectangle((x-.35,-.20),.70,.40,facecolor='#e7f0f2',edgecolor=A))
        label(x,0,name)
    for x,y,name in [(1.7,3.4,'$g_L$'),(4.1,5.9,'$J$'),(6.6,8.3,'$g_R$')]:
        line([x,y],[0,0],'-' if name=='$J$' else '--')
        label((x+y)/2,.20,name)
    for x in [3.75,6.25]:
        line([x,x],[.20,1.24])
        line([x-.44,x+.44],[.88,.88],':',B)
        label(x,1.45,'VNA port '+('1' if x<5 else '2'))
    label(5,.88,'Chip plane')
    for x,y,name in [(1.35,.21,'Left drain'),(8.65,.21,'Right drain'),(3.75,-.21,'Loss trim')]:
        d = np.sign(y)
        line([x,x],[y,d*.64],'--')
        line(x+np.array([0,.09,-.09,.09,-.09,0]),d*np.linspace(.64,1.06,6))
        line([x,x],[d*1.06,d*1.17])
        line([x-.16,x+.16],[d*1.17,d*1.17])
        label(x,d*1.43,name+r' (50 $\Omega$)')
    for x in [1.35,8.65]:
        line([x,x],[-.20,-.82],':',GOLD)
        label(x,-1.02,'Weak tap')
    label(6.0,-.61,'Dashed links: flux-tunable SQUID couplers')
    fig.savefig(OUT/'chip_layout.pdf')
    plt.close(fig)


def readout():
    k,d,c = [table(s) for s in ('kerr_limits','scan_drift','calibration_limits')]
    fig,axs=plt.subplots(2,2,figsize=(7,4.7),layout='constrained')
    for kh,col,style in [(16.111111111,A,'o-'),(200,GOLD,'s--'),(1000,B,'^:')]:
        rows=k[(k['u']==1)&np.isclose(k['K_Hz'],kh)&(k['inner_detune_MHz']==0)]
        for ax,key in zip(axs[0],['gap','rec']):
            y = np.hypot(rows['gap_bias_real'],rows['gap_bias_imag']) if key=='gap' else rows['reciprocity']
            ax.loglog(rows['nmax'],y,style,ms=3,color=col,label=f'{kh:.0f} Hz/photon')
    axs[0,0].axhline(.010833,color=INK,ls='-.',lw=.8)
    axs[0,0].set(ylabel=r'$|\delta\mathcal{G}|/(2\pi)^2$ (MHz$^2$)',xlabel='Peak occupation (photons)')
    axs[0,1].set(ylabel=r'Maximum $|S_{12}-S_{21}|$',xlabel='Peak occupation (photons)')
    axs[0,0].legend(fontsize=6.5)
    for t,col,style in [(.3,A,'o-'),(3,B,'s--')]:
        v=d[(d['sequence']=='ABBA')&(d['noise']=='flicker')&(d['u']==1)&(d['dwell_s']==t)]
        axs[1,0].plot(v['amplitude'],v['reversals']/v['trials'],style,color=col,ms=4,label=f'{t:g} s')
    axs[1,0].set(xlabel=r'Flux amplitude at 1 Hz ($\mu\Phi_0/\sqrt{\mathrm{Hz}}$)',ylabel='Pole reversal fraction',ylim=(-.05,1.08))
    axs[1,0].legend()
    for n,delay,key,col,style,label in [(3,20,'relative',A,'o-','Three, relative'),(3,20,'absolute',B,'s--','Three, absolute'),
                                         (4,0,'absolute',GOLD,'^:','Four, corrected delay'),(4,20,'absolute',INK,'x-.','Four, 20 ps')]:
        v=c[(c['tones']==n)&(c['outer_MHz']!=6)&(c['delay_ps']==delay)&(c['u']==.25)&(c['static_rms']==.01)]
        axs[1,1].semilogx(v['dwell_s'],v[key]/v['trials'],style,color=col,ms=3,label=label)
    axs[1,1].set(xlabel='Dwell per tone and input (s)',ylabel='Decision fraction',ylim=(-.05,1.1))
    axs[1,1].legend(fontsize=6.3)
    for ax,name in zip(axs.flat,['(a) Fitted gap bias in A','(b) Drive-direction dependence','(c) Full exchange with flicker drift','(d) Quarter exchange, 1% static error']):
        ax.set_title(name,loc='left',fontsize=9)
    fig.savefig(OUT/'readout_limits.pdf')
    plt.close(fig)


def controls():
    e=table('load_echo')
    e=e[e['u']==1]
    fig,axs=plt.subplots(1,4,figsize=(7.1,2.18),layout='constrained')
    for ax,field,title in zip(axs[:3],['delta_M_left','delta_C','abs_gap_bias'],
                              [r'(a) $|\delta M_L|$',r'(b) $|\delta C|$',r'(c) $|\delta\eta_s|$ (MHz$^2$)']):
        x,y=np.unique(e['delay_ns']),np.unique(e['r'])
        z=np.log10(abs(e[field].reshape(len(y),len(x))))
        im=ax.contourf(x,y,z,levels=np.arange(-7,1),cmap='viridis',extend='both')
        ax.set(xscale='log',yscale='log',xlabel='Return time (ns)',title=title)
        ax.title.set_fontsize(8)
        if ax==axs[0]:
            ax.set_ylabel('Reflection amplitude')
    fig.colorbar(im,ax=list(axs[:3]),orientation='horizontal',label='Base-10 logarithm',shrink=.67,pad=.04,aspect=30)
    v=table('loss_exchange')
    v=v[v['dwell_s']==3]
    for u,col in [(0,INK),(.5,GOLD),(1,A)]:
        r=v[v['u']==u]
        axs[3].plot(r['k1_halfstep_MHz']*1000,r['joint']/r['trials'],'o-',color=col,ms=3,label=f'$u={u:g}$')
    axs[3].set(title='(d) Joint decision',xlabel='Loss step (kHz)',ylabel='Fraction',ylim=(-.06,1.08))
    axs[3].title.set_fontsize(8)
    axs[3].legend(fontsize=6)
    fig.savefig(OUT/'load_controls.pdf')
    plt.close(fig)


if __name__=='__main__':
    chip()
    readout()
    controls()
