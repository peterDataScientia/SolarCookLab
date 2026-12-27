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
out=Path('thermal/results/tanzania_paired');out.mkdir(parents=True,exist_ok=True)
rows=[]
# Equal bulk solid volume, idealized fully dense slab, fixed common geometry.
# Horizontal irradiance proxy, no measured reflector gain or tracking in Iringa.
V=2.47/3186
A=.308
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
   energy=V*float(cv.integrate(50,sol.y[2,-1]))/1000
   rows.append(dict(stored_energy_kJ=energy,heating_rate_C_min=(sol.y[1,-1]-30)/(sol.t[-1]/60),sample=sample,date=day['date'],quantile=day['quantile'],parameter_set=i,status=status,elapsed_min=sol.t[-1]/60,peak_water_C=max(sol.y[1]),peak_storage_C=max(sol.y[2]),final_water_C=sol.y[1,-1]))
d=pd.DataFrame(rows);d.to_csv(out/'comparison.csv',index=False)
print(d.groupby(['sample','status']).size().to_string())
print(d.groupby('sample')[['peak_water_C','peak_storage_C']].agg(['min','mean','max']).to_string())
print('cases',len(d),'conditional predictions only; no extrapolation, no boiling model')
assert len(d)==4*36*12

# Paired comparisons only among cases reaching the target for every material.
keys=['date','quantile','parameter_set']
ok=d[d.status=='reached_95']
wide=ok.pivot(index=keys,columns='sample',values=['elapsed_min','stored_energy_kJ','heating_rate_C_min']).dropna()
wide.to_csv(out/'paired_cases.csv')
pairs=[]
from itertools import combinations
for metric in ['elapsed_min','stored_energy_kJ','heating_rate_C_min']:
 for a,b in combinations(sorted(d['sample'].unique()),2):
  delta=wide[metric][a]-wide[metric][b]
  pairs.append(dict(metric=metric,A=a,B=b,n=len(delta),mean_difference=delta.mean(),median_difference=delta.median(),p05=delta.quantile(.05),p95=delta.quantile(.95),fraction_A_greater=(delta>0).mean()))
pd.DataFrame(pairs).to_csv(out/'paired_differences.csv',index=False)
print('Complete matched cases',len(wide),'of',len(days)*len(params))
print(wide.groupby(level=0).mean().mean().to_string())
print(pd.DataFrame(pairs).to_string(index=False))
print('Scenario quantiles are not statistical confidence intervals. Energy is relative to initial storage at 50 C, evaluated at water target, not recoverable heat.')
