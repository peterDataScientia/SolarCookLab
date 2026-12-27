"""Provisional three-node model; no claim of material-specific validation."""
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from pathlib import Path
d=pd.read_csv('thermal/data/saxena_fig5.csv')
assert len(d)==84 and not d.isna().any().any()
# Al tray base and walls, assumed rectangular; pots idealized.
C=np.array([(.38*.4+2*(.38+.4)*.1)*.0005*2700*900,4348.39,2.47*930])
A=.38
# eta, absorber-water, absorber-storage, absorber-ambient, water-ambient, storage-ambient
lo=np.array([.05,.05,.05,.05,.01,.01])
hi=np.array([.95,30,30,20,10,10])
def predict(day,p):
    z=d[d.day==day]; t=z.time_min.to_numpy()*60
    g=z.irradiance_W_m2.to_numpy(); a=z.ambient_C.to_numpy()
    y0=[z.absorber_C.iloc[0],z.water_C.iloc[0],z.absorber_C.iloc[0]]
    eta,hpw,hps,hpa,hwa,hsa=p
    def rhs(s,y):
        P,W,S=y; Ta=np.interp(s,t,a); G=np.interp(s,t,g)
        qpw=hpw*(P-W); qps=hps*(P-S)
        return np.array([eta*A*G-qpw-qps-hpa*(P-Ta),qpw-hwa*(W-Ta),qps-hsa*(S-Ta)])/C
    return solve_ivp(rhs,(0,t[-1]),y0,t_eval=t,rtol=1e-6,atol=1e-7,max_step=120).y.T
# Fit only pre-boiling heating (fixed <=90 min) on days 1-3.
# Day 4 is a held-out trial, not external validation. Storage initial T assumed.
def residual(p):
    return np.concatenate([(predict(i,p)[1:7,:2]-d[d.day==i][['absorber_C','water_C']].to_numpy()[1:7]).ravel() for i in (1,2,3)])
fits=[least_squares(residual,x,bounds=(lo,hi),max_nfev=150,diff_step=1e-3) for x in ([.5,4,4,2,.5,.5],[.7,8,1,4,1,1])]
f=min(fits,key=lambda x:x.cost)
print('parameters',f.x,'cost',f.cost,'success',f.success)
print('Jacobian singular values',np.linalg.svd(f.jac,compute_uv=False))
out=Path('thermal/results/saxena_physics');out.mkdir(parents=True,exist_ok=True)
rows=[]
for i in range(1,5):
    z=d[d.day==i].copy(); y=predict(i,f.x)
    z[['pred_absorber_C','pred_water_C','pred_storage_C']]=y
    err=y[1:7,:2]-z[['absorber_C','water_C']].to_numpy()[1:7]
    print('day',i,'preboil RMSE absorber/water',np.sqrt(np.mean(err**2,axis=0)))
    rows.append(z)
pd.concat(rows).to_csv(out/'profiles.csv',index=False)
pd.DataFrame({'parameter':['eta','Hpw','Hps','Hpa','Hwa','Hsa'],'value':f.x}).to_csv(out/'parameters.csv',index=False)
print('Full profiles diagnostic only: no evaporation or boiling model; storage temperature unobserved; source digitization and initial storage temperature require verification.')
