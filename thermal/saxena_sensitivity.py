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
def predict(day,p,offset=0):
    z=d[d.day==day]; t=z.time_min.to_numpy()*60
    g=z.irradiance_W_m2.to_numpy(); a=z.ambient_C.to_numpy()
    y0=[z.absorber_C.iloc[0],z.water_C.iloc[0],z.absorber_C.iloc[0]+offset]
    eta,hpw,hps,hpa,hwa,hsa=p
    def rhs(s,y):
        P,W,S=y; Ta=np.interp(s,t,a); G=np.interp(s,t,g)
        qpw=hpw*(P-W); qps=hps*(P-S)
        return np.array([eta*A*G-qpw-qps-hpa*(P-Ta),qpw-hwa*(W-Ta),qps-hsa*(S-Ta)])/C
    return solve_ivp(rhs,(0,t[-1]),y0,t_eval=t,rtol=1e-6,atol=1e-7,max_step=120).y.T

# Profile fixed storage conductance and initial storage temperature.
# Fit remaining parameters on days 1-3 only.
def residual(p,offset,days=(1,2,3)):
    return np.concatenate([(predict(i,p,offset)[1:7,:2]-d[d.day==i][['absorber_C','water_C']].to_numpy()[1:7]).ravel() for i in days])
seed=np.array([.31478549,3.14739318,1.59146027,.30632302,.32155174,.01201653])
rows=[]
for offset in (-15,0,15):
    for hsa in (.01,.1,.5,1.0):
        def pack(x): return np.r_[x,hsa]
        f=least_squares(lambda x:residual(pack(x),offset),seed[:5],bounds=(lo[:5],hi[:5]),max_nfev=100,diff_step=1e-3)
        p=pack(f.x)
        tr=np.sqrt(np.mean(residual(p,offset)**2))
        te=np.sqrt(np.mean(residual(p,offset,(4,)).reshape(-1,2)**2,axis=0))
        sv=np.linalg.svd(f.jac,compute_uv=False)
        storage=predict(4,p,offset)[6,2]
        row=dict(offset_C=offset,Hsa=hsa,train_RMSE=tr,test_absorber_RMSE=te[0],test_water_RMSE=te[1],storage_90min_C=storage,eta=p[0],Hpw=p[1],Hps=p[2],Hpa=p[3],Hwa=p[4],jacobian_condition=sv[0]/max(sv[-1],1e-15),converged=f.success)
        rows.append(row);print(row,flush=True)
out=Path('thermal/results/saxena_sensitivity');out.mkdir(parents=True,exist_ok=True)
pd.DataFrame(rows).to_csv(out/'sensitivity.csv',index=False)
print('Day 4 scores diagnostic only; do not select parameters using held-out scores. Source digitization remains provisional.')
