import json
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from pathlib import Path
p=json.load(open('thermal/data/saxena_stage09_frozen.json'))
assert len(p)==12
C0=np.array([374.22,4348.39,2297.1])
duration=315*60
# Reported endpoint checks, not paired initial conditions.
# Added capacity and loss scaling are diagnostic counterfactuals, not fitted properties.
rows=[]
for i,r in enumerate(p):
 for Ta in (30,35,40):
  for S0 in (129,135.6):
   for extra in (0,2000,5000):
    for scale in (1,.5,.25):
     C=C0+np.array([extra,0,0])
     y0=np.array([132.7,95.798,S0])
     H=np.array([r['Hpa'],r['Hwa'],r['Hsa']])*scale
     def rhs(t,y):
      P,W,S=y[:3]; qpw=r['Hpw']*(P-W); qps=r['Hps']*(P-S)
      loss=H*(y[:3]-Ta)
      return np.r_[ (np.array([-qpw-qps,qpw,qps])-loss)/C,loss]
     y=solve_ivp(rhs,(0,duration),np.r_[y0,0,0,0],rtol=1e-9,atol=1e-9,max_step=60).y[:,-1]
     E0=C@(y0-Ta); Ef=C@(y[:3]-Ta)
     rows.append(dict(scenario=i,ambient=Ta,S0=S0,extra_capacity_J_K=extra,loss_scale=scale,water_final=y[1],storage_final=y[2],initial_energy_J=E0,final_energy_J=Ef,absorber_loss_J=y[3],water_loss_J=y[4],storage_loss_J=y[5],closure_J=E0-Ef-sum(y[3:]),endpoint_error=np.sqrt(((y[1]-64.2)**2+(y[2]-65)**2)/2)))
d=pd.DataFrame(rows)
out=Path('thermal/results/saxena_budget');out.mkdir(parents=True,exist_ok=True)
d.to_csv(out/'budget.csv',index=False)
print(d.groupby(['extra_capacity_J_K','loss_scale'])[['water_final','storage_final','endpoint_error','absorber_loss_J','water_loss_J','storage_loss_J']].mean().to_string())
print('cases',len(d),'max closure J',d.closure_J.abs().max())
print('Counterfactuals only; added capacity and loss scaling not measured. No parameter selection or refitting.')
