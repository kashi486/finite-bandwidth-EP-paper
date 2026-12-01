"""Make print-size vector figures from the circuit and archived simulation arrays."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

HERE = Path(__file__).resolve().parent
OUT = HERE.parent
INK, A, B, GOLD = '#252d34', '#237380', '#8c4935', '#716499'
plt.rcParams.update({'font.size':8., 'font.family':'DejaVu Sans', 'pdf.fonttype':42,
                     'axes.spines.top':False, 'axes.spines.right':False, 'axes.labelcolor':INK,
                     'axes.edgecolor':'#67737b','axes.linewidth':.7,'xtick.direction':'out',
                     'ytick.direction':'out','legend.frameon':False,'legend.fontsize':7.3,
                     'lines.linewidth':1.6, 'savefig.facecolor':'white'})


def device():
    fig, ax = plt.subplots(figsize=(7.0,1.82))
    ax.set(xlim=(0,10),ylim=(-1.18,1.23))
    ax.axis('off')
    nodes = [(1.2,'$c_L$'),(3.65,'$a_1$'),(6.35,'$a_2$'),(8.8,'$c_R$')]
    for i,(x,n) in enumerate(nodes):
        inner = i in (1,2)
        box=FancyBboxPatch((x-.48,-.3),.96,.6,boxstyle='round,pad=0.05,rounding_size=0.11',
                           facecolor='#dfecf0' if inner else '#f3e6d9',edgecolor=INK,lw=.9)
        ax.add_patch(box)
        ax.text(x,0,n,ha='center',va='center',fontsize=13)
        ax.plot([x,x],[.36,.75],color=INK,lw=.85,ls='-' if inner else '--')
        ax.plot([x-.22,x+.22],[.75,.75],color=INK,lw=1.8)
        name=['Left cold load','VNA port 1','VNA port 2','Right cold load'][i]
        ax.text(x,.88,name,ha='center',fontsize=8.5)
        rate=[r'$\kappa_{e,L}$',r'$k_{e,1}$',r'$k_{e,2}$',r'$\kappa_{e,R}$'][i]
        ax.text(x+.11,.46,rate,va='center',fontsize=8)
    for (x,_),(y,_),label in zip(nodes,nodes[1:],['$g_L$','$J$','$g_R$']):
        ax.plot([x+.54,y-.54],[0,0],color=INK,lw=1.1,ls='-' if label=='$J$' else '--')
        ax.text((x+y)/2,.12,label,ha='center',fontsize=10)
    ax.plot([3.65,3.65],[-.36,-.7],color=INK,lw=.85,ls='--')
    ax.plot([3.43,3.87],[-.70,-.70],color=INK,lw=1.8)
    ax.text(3.65,-.99,'Loss trim, $4J$',ha='center')
    ax.plot([3.10,3.10,3.53],[-.34,-.44,-.44],color='#59616a',lw=.7)
    ax.plot([3.77,6.90,6.90],[-.44,-.44,-.34],color='#59616a',lw=.7)
    for x,label in [(1.2,'Auxiliary'),(5,'Inner system'),(8.8,'Auxiliary')]:
        ax.text(x,-.58,label,ha='center',color='#59616a',fontsize=7.6)
    fig.subplots_adjust(0,.01,1,.99)
    fig.savefig(OUT/'circuit.pdf')
    plt.close(fig)


def spectroscopy():
    p = np.genfromtxt(HERE/'poles.csv',delimiter=',',names=True)
    s = np.genfromtxt(HERE/'spectra.csv',delimiter=',',names=True)
    fig,axs=plt.subplots(1,2,figsize=(7,2.55),layout='constrained')
    ax=axs[0]
    for i,mask,col in [('A',p['exchange']>=0,A),('B',p['exchange']<=0,B)]:
        for k in [1,2]:
            x,y=p[f'p{k}_real_MHz'][mask],p[f'p{k}_imag_MHz'][mask]
            if i=='B':
                # Imaginary parts coincide in B, so order the two branches by real part.
                x = abs(x)*(1 if k==1 else -1)
            ax.plot(x,y,color=col,lw=1.15)
            end=-1 if i=='A' else 0
            ax.plot(x[end],y[end],'o' if i=='A' else 's',ms=5,color=col)
    ax.plot(0,-1.38016,'D',ms=4,color=INK)
    ax.text(.016,-1.407,'Equal widths',fontsize=7)
    ax.text(.017,-1.19,'A',color=A)
    ax.text(.22,-1.325,'B',color=B)
    ax.set(xlabel=r'Re $z/(2\pi)$ (MHz)',ylabel=r'Im $z/(2\pi)$ (MHz)',
           xlim=(-.28,.28),ylim=(-1.72,-1.115))
    ax=axs[1]
    for label,col,ls in [('22',B,'-'),('11',A,'--'),('21',GOLD,':')]:
        field=s[f'A_S{label}_I']-s[f'B_S{label}_I']+1j*(s[f'A_S{label}_Q']-s[f'B_S{label}_Q'])
        ax.plot(s['offset_MHz'],1e3*abs(field),color=col,ls=ls,label='$S_{'+label+'}$')
    ax.set(xlabel='Drive offset (MHz)',ylabel=r'$10^3\,|S_{ij}^{A}-S_{ij}^{B}|$',xlim=(-5,5),ylim=(0,29))
    ax.legend(loc='upper right')
    for ax,label in zip(axs,['(a) Slow poles','(b) Exchange signal']):
        ax.set_title(label,loc='left',fontsize=9.2)
    fig.savefig(OUT/'spectroscopy.pdf')
    plt.close(fig)


def decisions():
    with (HERE/'detection.csv').open() as handle:
        data=list(csv.DictReader(handle))
    fig,axs=plt.subplots(1,2,figsize=(7.,2.48),layout='constrained')
    ax=axs[0]
    for case,key,label,col,style,marker in [
            ('full','opposite_count','Full, opposite signs',A,'-','o'),
            ('quarter','opposite_count','Quarter, opposite signs',B,'-','s'),
            ('quarter','relative_count','Quarter, relative change',B,'--','^'),
            ('load_step','relative_count','Loading error, relative change',GOLD,':','D')]:
        rows=[r for r in data if r['case']==case]
        ax.semilogx([float(r['dwell_s'])*1000 for r in rows],
                    [int(r[key])/int(r['n']) for r in rows],marker=marker,ms=3,
                    color=col,ls=style,label=label)
    ax.set(xlabel='Integration per tone and input (ms)',ylabel='Decision probability',ylim=(-.04,1.06))
    ax.legend(loc='lower right',fontsize=6.4,facecolor='white',frameon=True,framealpha=.94)
    ax=axs[1]
    p=np.genfromtxt(HERE/'pole_fit_trials.csv',delimiter=',',names=True,dtype=None,encoding='utf-8')
    for u,col,label in [(1,A,'Setting A'),(-1,B,'Setting B')]:
        sel = p['setting'] == label[-1]
        bins = np.linspace(-.42,.32,75)
        # The first and last bins also retain values beyond the displayed range.
        for accepted, style in [(1,'-'), (0,'--')]:
            values = p['fit_real'][sel & (p['accepted']==accepted)]
            ax.hist(np.clip(values,bins[0],bins[-1]), bins=bins, histtype='step',
                    lw=1.4 if accepted else 1., ls=style, color=col,
                    label=label if accepted else None)
    for cut in [-.0541666667,.0541666667]:
        ax.axvline(cut,ls=':',color=INK,lw=.9)
    ax.set(xlabel=r'Fitted Re $\mathcal{G}/(2\pi)^2$ (MHz$^2$)',ylabel='Trials per bin',xlim=(-.42,.32))
    ax.legend(loc='upper left',fontsize=6.8)
    for ax,title in zip(axs,['(a) Three-tone measurements','(b) Independent pole fits']):
        ax.set_title(title,loc='left',fontsize=9.2)
    fig.savefig(OUT/'detection.pdf')
    plt.close(fig)


if __name__=='__main__':
    device()
    spectroscopy()
    decisions()
