"""Plot the primary stress sweep. Error bars use profile-cluster standard errors."""
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
rows=list(csv.DictReader(open('stress.csv')))
plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
fig,axes=plt.subplots(1,3,figsize=(7.1,2.6),layout='constrained',sharey=True)
for ax,(key,truth,title) in zip(axes,[('raw',0,'(a) Raw false alarms'),('accepted_detection',0,'(b) Validated false alarms'),('accepted_detection',1,'(c) Validated detections')]):
    for tones,color,mark in [('3','#226877','o'),('4','#a44721','s')]:
        sub=sorted([r for r in rows if r['sigma']=='0.0001' and r['b']=='0.0' and r['background']=='redrawn' and r['tones']==tones and int(r['swap'])==truth],key=lambda v:float(v['amp']))
        ax.errorbar([float(r['amp']) for r in sub],[100*float(r[key]) for r in sub],yerr=[196*float(r[key+'_se']) for r in sub],label=tones+' tones',marker=mark,color=color,lw=1.2,capsize=2)
    ax.set(xscale='log',xlabel='Background amplitude',title=title,ylim=(-4,104))
    ax.set_xticks([1e-4,1e-3],labels=['0.0001','0.001'])
axes[0].set_ylabel('Record pairs (%)');axes[0].legend(fontsize=8)
fig.savefig('background.pdf')
