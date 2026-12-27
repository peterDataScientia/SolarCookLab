import json
import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.integrate import solve_ivp
from pathlib import Path
p=pd.read_csv('thermal/results/gd/vector_properties.csv')
weather=pd.read_csv('thermal/results/climate/hourly.csv')
weather['date']=weather.eat.str[:10]
days=json.load(open('thermal/results/climate/representative_days.json'))
params=json.load(open('thermal/data/saxena_stage09_frozen.json'))
out=Path('thermal/results/tanzania_mass');out.mkdir(parents=True,exist_ok=True)
rows=[]; discharge=[]
# Equal bulk solid volume, idealized fully dense slab, fixed common geometry.
# Horizontal irradiance proxy, no measured reflector gain or tracking in Iringa.
V0=2.47/3186
A=.308
for factor in (0.5,1,2,3):
 V=V0*factor
 for sample,z in p.groupby('sample'):
  z=z.sort_values('temperature_C')
  cv=PchipInterpolator(z.temperature_C,z.Cv_MJ_m3_K*1e6,extrapolate=False)
  k=PchipInterpolator(z.temperature_C,z.k_W_m_K,extrapolate=False)
  for day in days:
   w=weather[weather.date==day['date']].iloc[6:19]
   t=np.arange(len(w))*3600
   G=w.ALLSKY_SFC_SW_DWN.to_numpy(); Ta=w.T2M.to_numpy()
   for i,r in enumerate(params):
    # Keep common contact and insulation assumptions; change material conductivity and capacity.
    def rhs(s,y):
     P,W,S=y
     # Outside measured domain terminate via events; clipped evaluations only for solver trial steps.
     x=np.clip(S,20,165)
     hps=A/(V/A/float(k(x))+r['Rcontact_area'])
     a=np.interp(s,t,Ta); g=np.interp(s,t,G)
     pw=r['Hpw']*(P-W); ps=hps*(P-S)
     return [(r['eta']*.38*g-pw-ps-r['Hpa']*(P-a))/374.22,(pw-r['Hwa']*(W-a))/4348.39,(ps-r['Hsa']*(S-a))/(V*float(cv(x)))]
    def low(s,y):return y[2]-20
    def high(s,y):return 165-y[2]
    def boil(s,y):return 95-y[1]
    for event in (low,high,boil):event.terminal=True;event.direction=-1
    sol=solve_ivp(rhs,(0,t[-1]),[50,30,50],events=(low,high,boil),rtol=1e-6,atol=1e-7,max_step=120)
    assert sol.success
    status=next((n for n,e in zip(['below_domain','above_domain','reached_95'],sol.t_events) if len(e)),'completed')
    if status=='reached_95':
     initial=sol.y[:,-1].copy()
     for ambient in (20,25,30):
      def cool(s,y):
       P,W,S=y[:3]; x=np.clip(S,20,165)
       hps=A/(V/A/float(k(x))+r['Rcontact_area'])
       pw=r['Hpw']*(P-W); ps=hps*(P-S)
       losses=r['Hpa']*(P-ambient)+r['Hwa']*(W-ambient)+r['Hsa']*(S-ambient)
       return [(-pw-ps-r['Hpa']*(P-ambient))/374.22,(pw-r['Hwa']*(W-ambient))/4348.39,(ps-r['Hsa']*(S-ambient))/(V*float(cv(x))),losses, -ps, max(ps,0),max(-ps,0),r['Hsa']*(S-ambient)]
      def threshold(s,y):return y[1]-85
      threshold.direction=-1;threshold.terminal=False
      q=solve_ivp(cool,(0,6*3600),np.r_[initial,0,0,0,0,0],events=(low,high,threshold),rtol=1e-7,atol=1e-8,max_step=120,dense_output=True)
      assert q.success
      end=q.y[:,-1]; closure=374.22*(initial[0]-end[0])+4348.39*(initial[1]-end[1])+V*float(cv.integrate(end[2],initial[2]))-end[3]
      hit=len(q.t_events[2])>0
      discharge.append(dict(volume_factor=factor,solid_volume_m3=V,nominal_mass_kg=V*float(z.density_kg_m3.iloc[0]),storage_charge_kJ=end[5]/1000,storage_discharge_kJ=end[6]/1000,storage_ambient_loss_kJ=end[7]/1000,sample=sample,date=day['date'],quantile=day['quantile'],parameter_set=i,ambient_C=ambient,initial_storage_C=initial[2],retention_min=q.t_events[2][0]/60 if hit else np.nan,retention_censored=not hit,elapsed_min=q.t[-1]/60,water_60min_C=q.sol(3600)[1] if q.t[-1]>=3600 else np.nan,water_180min_C=q.sol(10800)[1] if q.t[-1]>=10800 else np.nan,storage_net_release_kJ=end[4]/1000,closure_J=closure))
    energy=V*float(cv.integrate(50,sol.y[2,-1]))/1000
    rows.append(dict(volume_factor=factor,stored_energy_kJ=energy,heating_rate_C_min=(sol.y[1,-1]-30)/(sol.t[-1]/60),sample=sample,date=day['date'],quantile=day['quantile'],parameter_set=i,status=status,elapsed_min=sol.t[-1]/60,peak_water_C=max(sol.y[1]),peak_storage_C=max(sol.y[2]),final_water_C=sol.y[1,-1]))
d=pd.DataFrame(rows);d.to_csv(out/'comparison.csv',index=False)
print(d.groupby(['sample','status']).size().to_string())
print(d.groupby('sample')[['peak_water_C','peak_storage_C']].agg(['min','mean','max']).to_string())
print('cases',len(d),'conditional predictions only; no extrapolation, no boiling model')
assert len(d)==4*36*12*4


a=pd.DataFrame(discharge);a.to_csv(out/'discharge.csv',index=False)
keys=['volume_factor','date','quantile','parameter_set','ambient_C']
wide=a.pivot(index=keys,columns='sample',values='retention_min').dropna()
wide.to_csv(out/'paired_retention.csv')
print('discharge cases',len(a),'complete paired retention cases',len(wide),'censored',a.retention_censored.sum())
print('max energy closure J',a.closure_J.abs().max())
print(a.groupby(['volume_factor','sample','ambient_C'])[['retention_min','water_60min_C','water_180min_C','storage_net_release_kJ']].mean().to_string())
from itertools import combinations
rows=[]
for (factor,ambient),g in wide.groupby(level=['volume_factor','ambient_C']):
 for x,y in combinations(g.columns,2):
  z=g[x]-g[y];rows.append(dict(volume_factor=factor,ambient_C=ambient,A=x,B=y,n=len(z),mean_min=z.mean(),p05=z.quantile(.05),p95=z.quantile(.95),fraction_A_longer=(z>0).mean()))
b=pd.DataFrame(rows);b.to_csv(out/'paired_retention_differences.csv',index=False);print(b.to_string(index=False))
print('Conditional zero solar discharge, fixed ambient, no new food load; storage net release is not useful heat delivered to water.')

print(a.groupby(['volume_factor','sample','ambient_C'])[['storage_charge_kJ','storage_discharge_kJ','storage_ambient_loss_kJ']].mean().to_string())
print(d.groupby(['volume_factor','sample','status']).size().to_string())
print('Volume scaling changes idealized slab thickness; geometric fit not established. Fixed contact area and losses are assumptions.')
