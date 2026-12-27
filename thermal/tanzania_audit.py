import json, os
import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.integrate import solve_ivp
from pathlib import Path
p=pd.read_csv('prior/gd/vector_properties.csv')
weather=pd.read_csv('prior/climate/hourly.csv')
weather['date']=weather.eat.str[:10]
days=json.load(open('prior/climate/representative_days.json'))
params=json.load(open('thermal/data/saxena_stage09_frozen.json'))
out=Path('audit07_preflight' if os.getenv('PREFLIGHT') else 'audit07');out.mkdir(parents=True,exist_ok=True)
rows=[]; discharge=[]
if os.getenv('PREFLIGHT'):
 days=days[:1]
 params=params[:1]
# Equal bulk solid volume, idealized fully dense slab, fixed common geometry.
# Horizontal irradiance proxy, no measured reflector gain or tracking in Iringa.
V0=2.47/3186
A=.308
for mode,initial_T,factor in [('equal_mass',50,1),('equal_mass',50,2),('equal_volume',30,1),('equal_volume',30,2),('equal_volume',50,1),('equal_volume',50,2)]:
 V=V0*factor
 for sample,z in p.groupby('sample'):
  z=z.sort_values('temperature_C')
  V=factor*(2.47/float(z.density_kg_m3.iloc[0]) if mode=='equal_mass' else V0)
  L=V/A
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
    sol=solve_ivp(rhs,(0,t[-1]),[initial_T,30,initial_T],events=(low,high,boil),rtol=1e-6,atol=1e-7,max_step=120)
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
      discharge.append(dict(mode=mode,initial_T=initial_T,volume_factor=factor,solid_volume_m3=V,nominal_mass_kg=V*float(z.density_kg_m3.iloc[0]),storage_charge_kJ=end[5]/1000,storage_discharge_kJ=end[6]/1000,storage_ambient_loss_kJ=end[7]/1000,sample=sample,date=day['date'],quantile=day['quantile'],parameter_set=i,ambient_C=ambient,initial_storage_C=initial[2],retention_min=q.t_events[2][0]/60 if hit else np.nan,retention_censored=not hit,elapsed_min=q.t[-1]/60,water_60min_C=q.sol(3600)[1] if q.t[-1]>=3600 else np.nan,water_180min_C=q.sol(10800)[1] if q.t[-1]>=10800 else np.nan,storage_net_release_kJ=end[4]/1000,closure_J=closure))
    energy=V*float(cv.integrate(initial_T,sol.y[2,-1]))/1000
    rows.append(dict(mode=mode,initial_T=initial_T,Bi_upper=L*(A/r['Rcontact_area']+r['Hsa'])/A/float(z.k_W_m_K.min()),nominal_mass_kg=V*float(z.density_kg_m3.iloc[0]),volume_factor=factor,stored_energy_kJ=energy,heating_rate_C_min=(sol.y[1,-1]-30)/(sol.t[-1]/60),sample=sample,date=day['date'],quantile=day['quantile'],parameter_set=i,status=status,elapsed_min=sol.t[-1]/60,peak_water_C=max(sol.y[1]),peak_storage_C=max(sol.y[2]),final_water_C=sol.y[1,-1]))

d=pd.DataFrame(rows);a=pd.DataFrame(discharge)
d.to_csv(out/'heating.csv',index=False);a.to_csv(out/'cooling.csv',index=False)
assert len(d)==6*4*len(days)*len(params)
print('NASA metadata',json.load(open('prior/climate/audit.json'))[0]['units'])
print('Bi upper bound using summed boundary conductances and full slab thickness; conservative screening, not spatial validation')
print(d.groupby(['mode','initial_T','volume_factor','sample']).Bi_upper.agg(['min','max']).to_string())
print(d.groupby(['mode','initial_T','volume_factor','sample','status']).size().to_string())
keys=['date','quantile','parameter_set']
g=d[d.status=='reached_95']
wide=g.pivot(index=keys,columns=['mode','initial_T','volume_factor','sample'],values='elapsed_min').dropna()
wide.to_csv(out/'common_heating.csv')
print('Common heating scenarios',len(wide));print(wide.mean().to_string())
q=a.pivot(index=keys+['ambient_C'],columns=['mode','initial_T','volume_factor','sample'],values='retention_min').dropna()
q.to_csv(out/'common_retention.csv')
print('Common cooling scenarios',len(q));print(q.groupby(level='ambient_C').mean().T.to_string())
print('Max cooling energy closure J',a.closure_J.abs().max())
print('Below-domain cases are censored, not physical failures. Initial temperatures are assumed. No experimental validation.')
