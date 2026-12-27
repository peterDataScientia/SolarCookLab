import json
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from pathlib import Path
p=json.load(open('thermal/data/saxena_stage09_frozen.json'))
# Diagnostic equivalent-resistance split: preserve original steady absorber loss.
# This is not an independently measured glazing conductance.
rows=[]; profiles=[]
t=np.arange(0,316,15)*60
for i,r in enumerate(p):
 for Ta in (30,35,40):
  for S0 in (129,135.6):
   for Cg in (672,1344):
    for fraction in (.25,.5,.75):
     for Tg0 in (Ta,70,95):
      C=np.array([374.22,4348.39,2297.1,Cg])
      h=r['Hpa']; hpg=h/fraction; hga=h/(1-fraction)
      y0=np.array([132.7,95.798,S0,Tg0])
      def rhs(s,y):
       P,W,S,G=y[:4]
       pw=r['Hpw']*(P-W); ps=r['Hps']*(P-S); pg=hpg*(P-G)
       loss=np.array([r['Hwa']*(W-Ta),r['Hsa']*(S-Ta),hga*(G-Ta)])
       return np.r_[np.array([-pw-ps-pg,pw-loss[0],ps-loss[1],pg-loss[2]])/C,loss]
      sol=solve_ivp(rhs,(0,t[-1]),np.r_[y0,0,0,0],t_eval=t,rtol=1e-8,atol=1e-9,max_step=60)
      assert sol.success
      y=sol.y[:,-1]; closure=C@(y0-y[:4])-sum(y[4:])
      row=dict(case=len(rows),parameter_set=i,ambient_C=Ta,storage_initial_C=S0,glass_capacity_J_K=Cg,resistance_fraction=fraction,glass_initial_C=Tg0,Hpg=hpg,Hga=hga,water_final_C=y[1],storage_final_C=y[2],glass_final_C=y[3],closure_J=closure,endpoint_error=np.sqrt(((y[1]-64.2)**2+(y[2]-65)**2)/2))
      rows.append(row)
      for j,sec in enumerate(t):
       profiles.append(dict(case=row['case'],time_min=sec/60,absorber_C=sol.y[0,j],water_C=sol.y[1,j],storage_C=sol.y[2,j],glass_C=sol.y[3,j]))
d=pd.DataFrame(rows);out=Path('thermal/results/saxena_glazing');out.mkdir(parents=True,exist_ok=True)
d.to_csv(out/'summary.csv',index=False);pd.DataFrame(profiles).to_csv(out/'profiles.csv',index=False)
print(d.groupby(['glass_capacity_J_K','resistance_fraction'])[['water_final_C','storage_final_C','endpoint_error']].agg(['min','mean','max']).to_string())
print('cases',len(d),'max closure J',d.closure_J.abs().max())
print('Equivalent resistance diagnostic only; no measured glass conductances, no refit, no validation claim.')
assert len(d)==1296 and d.closure_J.abs().max()<1e-4
