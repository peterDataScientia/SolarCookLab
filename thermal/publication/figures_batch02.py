import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
plt.rcParams.update({'font.size':11,'font.weight':'bold','axes.labelweight':'bold','axes.linewidth':1.5,'xtick.major.width':1.5,'ytick.major.width':1.5,'svg.fonttype':'none','pdf.fonttype':42})
out=Path('thermal/publication/figures')
samples=['CG','CS','UG','US']
keys=['date','quantile','parameter_set']
def read(root,name):
 p=list(Path(root).rglob(name));assert len(p)==1,p
 return pd.read_csv(p[0])
def save(fig,name):
 for ext in ['png','svg','pdf']:fig.savefig(out/f'{name}.{ext}',dpi=600,bbox_inches='tight')
 plt.close(fig)
def panels():
 return plt.subplots(1,2,figsize=(10,4.5),layout='constrained')
def dot(ax,w,label):
 for i,s in enumerate(samples):
  z=w[s];ax.scatter(i,z.mean(),s=60);ax.vlines(i,z.quantile(.05),z.quantile(.95),lw=2)
 ax.set_xticks(range(4),samples);ax.set_ylabel(label)
def finish(fig,axs,name):
 for ax,l in zip(axs,'AB'):
  ax.set_title(l,loc='left',fontweight='bold');ax.spines[['top','right']].set_visible(False)
 save(fig,name)
d=read('mass','comparison.csv');a=read('mass','discharge.csv')
assert len(d)==6912
h=d[(d.volume_factor==1)&(d.status=='reached_95')]
fig,axs=panels()
for ax,m,label in zip(axs,['elapsed_min','stored_energy_kJ'],['Heating time (min)','Stored energy above initial (kJ)']):
 w=h.pivot(index=keys,columns='sample',values=m).dropna();assert len(w)==418
 dot(ax,w,label)
fig.supxlabel('Matched scenarios: mean and P05–P95 (n = 418)',fontsize=9)
finish(fig,axs,'Fig04_heating')
fig,axs=panels()
z=a[(a.volume_factor==1)&(a.ambient_C==25)]
for ax,m,label in zip(axs,['retention_min','water_180min_C'],['95–85 °C retention (min)','Water temperature at 180 min (°C)']):
 w=z.pivot(index=keys,columns='sample',values=m).dropna();dot(ax,w,label)
fig.supxlabel('Ambient 25 °C; matched scenarios, mean and P05–P95',fontsize=9)
finish(fig,axs,'Fig05_retention')
fig,axs=panels()
for s in samples:
 q=d[d['sample']==s].groupby('volume_factor').status.apply(lambda x:100*x.eq('reached_95').mean())
 axs[0].plot(q.index,q.values,marker='o',label=s)
 q=a[(a['sample']==s)&(a.ambient_C==25)].groupby('volume_factor').storage_discharge_kJ.mean()
 axs[1].plot(q.index,q.values,marker='o',label=s)
for ax,label in zip(axs,['Target attainment (%)','Gross storage discharge (kJ)']):
 ax.set_xlabel('Solid volume multiplier');ax.set_ylabel(label);ax.legend(frameon=False)
fig.supxlabel('Discharge conditional on target attainment; ambient 25 °C',fontsize=9)
finish(fig,axs,'Fig06_volume')
p=read('pareto','pareto_all.csv');assert len(p)==96
p.to_csv(out/'pareto_plot_data.csv',index=False)
fig,axs=panels()
for ax,control in zip(axs,['direct','series_reference']):
 z=p[(p.control==control)&(p.ambient_C==25)]
 for s in samples:
  q=z[z['sample']==s].sort_values('volume_factor')
  ax.plot(q.heating_delta_min,q.retention_delta_min,marker='o',label=s)
 ax.axvline(0,color='black',ls='--',lw=1);ax.set_xlabel('Heating penalty (min)');ax.set_ylabel('Retention gain (min)');ax.legend(frameon=False);ax.set_title(control.replace('_',' '),fontsize=10)
save(fig,'Fig07_controls')
fig,axs=panels()
for ax,control in zip(axs,['direct','series_reference']):
 z=p[(p.control==control)&(p.ambient_C==25)]
 for s in samples:
  q=z[z['sample']==s]
  ax.scatter(q.heating_delta_min,q.water180_delta_C,s=40+300*(q.success_fraction-.9),label=s)
 ax.set_xlabel('Heating penalty (min)');ax.set_ylabel('180 min water temperature gain (°C)');ax.legend(frameon=False);ax.set_title(control.replace('_',' '),fontsize=10)
fig.supxlabel('All 16 configurations nondominated in four objectives; marker size scales with success fraction',fontsize=9)
save(fig,'Fig09_pareto')
print('Batch 02 generated')
