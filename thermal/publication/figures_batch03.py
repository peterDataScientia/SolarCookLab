import pandas as pd
import numpy as np
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
plt.rcParams.update({'font.size':11,'font.weight':'bold','axes.labelweight':'bold','axes.linewidth':1.5,'xtick.major.width':1.5,'ytick.major.width':1.5,'svg.fonttype':'none','pdf.fonttype':42})
out=Path('thermal/publication/figures')
def file(name):
 p=list(Path('inputs').rglob(name));assert len(p)==1,p
 return p[0]
def save(fig,name):
 for ext in ['png','svg','pdf']:fig.savefig(out/f'{name}.{ext}',dpi=600,bbox_inches='tight')
 plt.close(fig)
fig,ax=plt.subplots(figsize=(10,5.5));ax.set_xlim(0,10);ax.set_ylim(0,6);ax.axis('off')
def box(x,y,w,h,t):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.08',facecolor='#f1f5f9',edgecolor='#334155',linewidth=1.5))
 ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=10)
def arrow(a,b):
 ax.annotate('',xy=b,xytext=a,arrowprops=dict(arrowstyle='->',lw=1.6,color='#334155'))
box(.3,4.5,2.7,1,'Kakoko et al.\nMaterial properties')
box(3.65,4.5,2.7,1,'NASA POWER 2025\n36 representative days')
box(7,4.5,2.7,1,'Literature benchmark\n12 frozen parameter sets')
box(2.1,2.7,5.8,1,'Transient three-node energy balance\nAbsorber ↔ water; absorber ↔ storage')
for x in [1.65,5,8.35]:arrow((x,4.45),(5,3.78))
box(.3,.6,2.7,1.1,'Heating to 95 °C\nMatched comparisons')
box(3.65,.6,2.7,1.1,'Zero-solar cooling\nRetention and discharge')
box(7,.6,2.7,1.1,'Sensitivity and controls\nPareto and Biot screening')
for x in [1.65,5,8.35]:arrow((5,2.62),(x,1.8))
ax.text(5,.15,'Conditional model predictions; no independent experimental validation',ha='center',fontsize=9)
save(fig,'Fig01_methodology')
d=pd.read_csv(file('material_properties_interpolated.csv'));k=pd.read_csv(file('vector_properties.csv'))
assert len(d)==68 and len(k)==16
fig,axs=plt.subplots(2,2,figsize=(10,7),layout='constrained')
for ax,(m,label),letter in zip(axs.flat,[('density_kg_m3','Density (kg/m³)'),('Cv_MJ_m3_K','Volumetric heat capacity (MJ/m³ K)'),('k_W_m_K','Thermal conductivity (W/m K)'),('alpha_interpolated_mm2_s','Thermal diffusivity (mm²/s)')],'ABCD'):
 for s in ['CG','CS','UG','US']:
  z=d[d['sample']==s].sort_values('temperature_C');line,=ax.plot(z.temperature_C,z[m],label=s)
  q=k[k['sample']==s];ax.scatter(q.temperature_C,q['alpha_mm2_s' if m.startswith('alpha_') else m],color=line.get_color(),s=22)
 ax.set_xlabel('Temperature (°C)');ax.set_ylabel(label);ax.set_title(letter,loc='left');ax.legend(frameon=False,ncol=2)
fig.supxlabel('Markers: digitized literature knots; lines: PCHIP interpolation',fontsize=9)
save(fig,'Fig02_properties')
w=pd.read_csv(file('daily.csv'));s=pd.DataFrame(json.loads(file('representative_days.json').read_text()))
assert len(w)==364 and len(s)==36
w['date']=pd.to_datetime(w.date);s['date']=pd.to_datetime(s.date)
fig,axs=plt.subplots(2,1,figsize=(10,6),layout='constrained',sharex=True)
for ax,m,label,scale,letter in zip(axs,['solar_hourly_sum','ambient_mean'],['Daily solar exposure (kWh/m²)','Daily mean ambient temperature (°C)'],[1000,1],'AB'):
 ax.plot(w.date,w[m]/scale,color='#64748b',lw=.8,label='Complete local days')
 for q,marker in zip([.1,.5,.9],['v','o','^']):
  z=s[s['quantile']==q];ax.scatter(z.date,z[m]/scale,marker=marker,s=30,label=f'P{int(q*100)} selected')
 ax.set_ylabel(label);ax.set_title(letter,loc='left');ax.legend(frameon=False,ncol=4,fontsize=8)
axs[1].set_xlabel('Date (2025, EAT)')
save(fig,'Fig03_climate')
print('Figures 01–03 generated')
