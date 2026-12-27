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
def paired(w,metric,name):
 fig,ax=plt.subplots(figsize=(6.6,3.8))
 for i,mode in enumerate(['equal_volume','equal_mass']):
  vals=[w[(mode,50,1,s)].mean() for s in samples]
  ax.plot(samples,vals,marker=['o','s'][i],lw=1.8,label=['Equal volume (0.775 L)','Equal mass (2.47 kg)'][i])
 ax.set_ylabel(metric);ax.legend(frameon=False);ax.spines[['top','right']].set_visible(False)
 save(fig,name)
paired(h,'Time to 95 °C (min)','Fig08a_heating')
paired(r,'95–85 °C retention (min)','Fig08b_retention')
fig,ax=plt.subplots(figsize=(6.6,3.8))
for mode,t,f in [('equal_volume',30,1),('equal_volume',50,1),('equal_mass',50,1),('equal_mass',50,2)]:
 z=d[(d['mode']==mode)&(d.initial_T==t)&(d.volume_factor==f)]
 ax.plot(samples,z.groupby('sample').Bi_upper.max().reindex(samples),marker='o',label=f'{mode.replace("_"," ")}; {t} °C; {f}×')
ax.axhline(.1,ls='--',color='black',label='Bi = 0.1');ax.set_ylabel('Maximum conservative Biot number');ax.legend(frameon=False,fontsize=8);save(fig,'Fig10a_Biot')
fig,ax=plt.subplots(figsize=(6.6,3.8))
for t in [30,50]:
 ax.plot(samples,[h[('equal_volume',t,1,s)].mean() for s in samples],marker='o',label=f'Initial {t} °C')
ax.set_ylabel('Time to 95 °C (min)');ax.legend(frameon=False);save(fig,'Fig10b_initial_temperature')
h.mean().rename('heating_mean_min').to_csv(out/'matched_heating_means.csv')
r.mean().rename('retention_mean_min').to_csv(out/'matched_retention_means.csv')
print('Created',len(list(out.iterdir())),'files')
