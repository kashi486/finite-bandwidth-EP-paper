"""Plot the validated detection rate and the larger stationary-control alarm rate."""
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
with open('sweep9.csv') as f:
    data=list(csv.DictReader(f))
fig, axes=plt.subplots(2,2,figsize=(7,3.9),sharex=True,sharey='row',layout='constrained')
for j,a in enumerate([3e-5,3e-4]):
    axes[0,j].set_title(['Weaker drift, $a=3\\times10^{-5}$','Stronger drift, $a=3\\times10^{-4}$'][j],fontsize=10)
    for t,col,ls in [(3,'#00756b','-'),(4,'#ab512b','--')]:
        groups=[[r for r in data if int(r['tones'])==t and float(r['a'])==a and r['hyp']==h] for h in ('swap','fixed_forward','fixed_reverse')]
        x=[float(r['A']) for r in groups[0]]
        for i,g in enumerate(([groups[0]],groups[1:])):
            def val(key):return np.max([[100*float(r[key]) for r in group] for group in g],axis=0)
            ax=axes[i,j]
            ax.fill_between(x,val('lo'),val('hi'),color=col,alpha=.12,linewidth=0)
            ax.plot(x,val('rate'),color=col,linestyle=ls,lw=1.6,label=f'{t} tones')
    for i,goal in enumerate([90,5]):
        ax=axes[i,j]
        ax.axhline(goal,color='.45',ls=':',lw=.9)
        ax.set_ylim(0,102 if i==0 else 6)
        ax.spines[['top','right']].set_visible(False)
        ax.tick_params(labelsize=8)
    axes[1,j].set_xlabel('Exchange amplitude $A$')
axes[0,0].set_ylabel('Detection (%)')
axes[1,0].set_ylabel('False alarms (%)')
axes[0,0].legend(fontsize=8,frameon=False,loc='lower right')
fig.savefig('resolution9.pdf')
