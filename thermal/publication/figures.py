import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
import figentra
from importlib.metadata import version
print('Figentra version',version('figentra'))
# Explicit matplotlib styling until Figentra API is verified.
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'font.weight':'bold','axes.labelweight':'bold','axes.linewidth':1.5,'xtick.major.width':1.5,'ytick.major.width':1.5,'pdf.fonttype':42,'svg.fonttype':'none'})
out=Path('publication_figures');out.mkdir(exist_ok=True)
d=pd.read_csv('stage07/audit07/heating.csv')
a=pd.read_csv('stage07/audit07/cooling.csv')
keys=['date','quantile','parameter_set']
cols=['mode','initial_T','volume_factor','sample']
h=d[d.status=='reached_95'].pivot(index=keys,columns=cols,values='elapsed_min').dropna()
r=a.pivot(index=keys+['ambient_C'],columns=cols,values='retention_min').dropna().xs(25,level='ambient_C')
assert len(h)==397 and len(r)==397
samples=['CG','CS','UG','US']
def save(fig,name):
 for ext in ['svg','pdf','png']:
  fig.savefig(out/f'{name}.{ext}',dpi=600,bbox_inches='tight')
 plt.close(fig)
def dots(ax,w,metric,groups):
 for i,(mode,t,f,label) in enumerate(groups):
  vals=[w[(mode,t,f,s)].mean() for s in samples]
  ax.scatter(np.arange(4)+(i-(len(groups)-1)/2)*.17,vals,marker=['o','s','^','D'][i],s=55,label=label)
 ax.set_xticks(range(4),samples);ax.set_ylabel(metric)
 ax.legend(loc='lower center',bbox_to_anchor=(.5,1.02),frameon=False,fontsize=8,ncol=2)
 ax.spines[['top','right']].set_visible(False)
groups=[('equal_volume',50,1,'Equal volume (0.775 L)'),('equal_mass',50,1,'Equal mass (2.47 kg)')]
fig,axs=plt.subplots(1,2,figsize=(10,4.5),layout='constrained')
for ax,w,metric,label in zip(axs,[h,r],['Heating time difference (min)','Retention time difference (min)'],['A','B']):
 for i,(mode,t,f,desc) in enumerate(groups):
  delta=w[(mode,t,f,'CS')]-w[(mode,t,f,'CG')]
  lo,hi=delta.quantile([.05,.95]);mean=delta.mean()
  ax.hlines(i,lo,hi,lw=2.2);ax.scatter(mean,i,s=65,zorder=3)
 ax.axvline(0,color='black',ls='--',lw=1)
 ax.set_yticks([0,1],['Equal volume','Equal mass']);ax.invert_yaxis()
 ax.set_xlabel(metric);ax.set_title(label,loc='left',fontweight='bold')
 ax.spines[['top','right']].set_visible(False)
fig.suptitle('Craton soapstone minus Craton granite',fontweight='bold')
fig.supxlabel('Points: scenario means; intervals: 5th–95th percentiles (n = 397)',fontsize=9)
save(fig,'Fig08_comparison')
fig,axs=plt.subplots(1,2,figsize=(10,4.5),layout='constrained')
for i,(mode,f) in enumerate([('equal_volume',1),('equal_volume',2),('equal_mass',1),('equal_mass',2)]):
 z=d[(d['mode']==mode)&(d.initial_T==50)&(d.volume_factor==f)]
 axs[0].scatter(np.arange(4)+(i-1.5)*.15,z.groupby('sample').Bi_upper.max().reindex(samples),marker=['o','s','^','D'][i],label=f'{mode.replace("_"," ")} {f}×')
axs[0].axhline(.1,ls='--',color='black');axs[0].set_xticks(range(4),samples);axs[0].set_ylabel('Maximum conservative Biot number');axs[0].set_ylim(0,.11)
axs[0].legend(loc='lower center',bbox_to_anchor=(.5,1.02),ncol=2,frameon=False,fontsize=8)
dots(axs[1],h,'Time to 95 °C (min)',[('equal_volume',30,1,'Initial 30 °C'),('equal_volume',50,1,'Initial 50 °C')])
axs[1].set_ylim(296,308)
for ax,label in zip(axs,['A','B']):ax.set_title(label,loc='left',fontweight='bold',pad=36)
save(fig,'Fig10_audit')
for w,name in [(h,'heating'),(r,'retention')]:
 rows=[]
 for mode,t,f,label in groups:
  delta=w[(mode,t,f,'CS')]-w[(mode,t,f,'CG')]
  rows.append(dict(mode=mode,n=len(delta),mean=delta.mean(),p05=delta.quantile(.05),p95=delta.quantile(.95)))
 pd.DataFrame(rows).to_csv(out/f'{name}_paired_differences.csv',index=False)
print('Created',len(list(out.iterdir())),'files')
