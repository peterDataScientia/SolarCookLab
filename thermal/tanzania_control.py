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
out=Path('thermal/results/tanzania_control');out.mkdir(parents=True,exist_ok=True)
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



# No storage: direct insulation loss Hsa, bracket with series-equivalent loss
# using the original reference contact conductance. No calibration of control.
controls=[]; cooling=[]
for day in days:
 w=weather[weather.date==day['date']].iloc[6:19]
 t=np.arange(len(w))*3600
 G=w.ALLSKY_SFC_SW_DWN.to_numpy(); Ta=w.T2M.to_numpy()
 for i,r in enumerate(params):
  for mode in ('direct','series_reference'):
   h=r['Hsa'] if mode=='direct' else 1/(1/r['Hsa']+r['Rcontact_area']/A)
   def rhs(s,y):
    P,W=y[:2]; a=np.interp(s,t,Ta); g=np.interp(s,t,G)
    pw=r['Hpw']*(P-W); loss=(r['Hpa']+h)*(P-a)+r['Hwa']*(W-a)
    return [(r['eta']*.38*g-pw-(r['Hpa']+h)*(P-a))/374.22,(pw-r['Hwa']*(W-a))/4348.39,r['eta']*.38*g,loss]
   def target(s,y):return y[1]-95
   target.terminal=True;target.direction=1
   sol=solve_ivp(rhs,(0,t[-1]),[50,30,0,0],events=target,rtol=1e-7,atol=1e-8,max_step=120)
   assert sol.success
   hit=bool(len(sol.t_events[0])); P,W,inp,loss=sol.y[:,-1]
   closure=inp-loss-374.22*(P-50)-4348.39*(W-30)
   key=dict(date=day['date'],quantile=day['quantile'],parameter_set=i,control=mode)
   controls.append(dict(**key,status='reached_95' if hit else 'completed',elapsed_min=sol.t[-1]/60,closure_J=closure))
   if hit:
    for ambient in (20,25,30):
     def cool(s,y):
      P,W=y[:2]; pw=r['Hpw']*(P-W); loss=(r['Hpa']+h)*(P-ambient)+r['Hwa']*(W-ambient)
      return [(-pw-(r['Hpa']+h)*(P-ambient))/374.22,(pw-r['Hwa']*(W-ambient))/4348.39,loss]
     def threshold(s,y):return y[1]-85
     threshold.direction=-1
     q=solve_ivp(cool,(0,21600),[P,W,0],events=threshold,rtol=1e-7,atol=1e-8,max_step=120,dense_output=True)
     assert q.success
     cooling.append(dict(**key,ambient_C=ambient,retention_min=q.t_events[0][0]/60 if len(q.t_events[0]) else np.nan,water_60min_C=q.sol(3600)[1],water_180min_C=q.sol(10800)[1],closure_J=374.22*(P-q.y[0,-1])+4348.39*(W-q.y[1,-1])-q.y[2,-1]))
b=pd.DataFrame(controls); b.to_csv(out/'controls.csv',index=False)
e=pd.DataFrame(cooling); e.to_csv(out/'control_cooling.csv',index=False)
a=pd.DataFrame(discharge); a.to_csv(out/'discharge.csv',index=False)
keys=['date','quantile','parameter_set']
j=d[d.status=='reached_95'].merge(b[b.status=='reached_95'],on=keys,suffixes=('_storage','_control'))
j['heating_delta_min']=j.elapsed_min_storage-j.elapsed_min_control
m=a.merge(e,on=keys+['ambient_C'],suffixes=('_storage','_control'))
for metric in ['retention_min','water_60min_C','water_180min_C']:
 m[metric+'_delta']=m[metric+'_storage']-m[metric+'_control']
j.to_csv(out/'paired_heating_control.csv',index=False);m.to_csv(out/'paired_cooling_control.csv',index=False)
print('Control heating',len(b),'cooling',len(e),'max closure J',max(b.closure_J.abs().max(),e.closure_J.abs().max()))
print(b.groupby(['control','status']).size().to_string())
print(j.groupby(['control','volume_factor','sample']).heating_delta_min.agg(['count','mean','median']).to_string())
print(m.groupby(['control','volume_factor','sample','ambient_C'])[['retention_min_delta','water_60min_C_delta','water_180min_C_delta']].mean().to_string())
print('Positive delta heating is slower; positive cooling delta is better. Conditional comparisons among target-reaching cases only; control losses assumed, not measured.')
