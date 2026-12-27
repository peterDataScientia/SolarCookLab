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

# Physical resistance scenarios, NOT measured packed-bed/contact properties.
# Reported base and side areas, nominal 5 mm layer, rock bulk conductivity 1.16.
# Effective conductivity and contact resistance are uncertain; bracket explicitly.
# Insulation thickness 20/50 mm reported inconsistently; assumed wool k=.04.
from itertools import product
Ab=.38*.4
As=2*(.38+.4)*.10
rows=[]
for Lins,keff,Rcontact in product((.02,.05),(.2,1.16),(.05,.2,.8)):
    Hsa_base=.04*Ab/Lins
    Hsa_side=.04*As/Lins
    Hsa=Hsa_base+Hsa_side
    Hps_base=Ab/(.005/keff+Rcontact)
    Hps_side=As/(.005/keff+Rcontact)
    Hps=Hps_base+Hps_side
    # contact resistance units m2 K/W; exploratory, not measured.
    def pack(x): return np.array([x[0],x[1],Hps,x[2],x[3],Hsa])
    def res(x,days=(1,2,3)):
        return np.concatenate([(predict(i,pack(x))[1:7,:2]-d[d.day==i][['absorber_C','water_C']].to_numpy()[1:7]).ravel() for i in days])
    f=least_squares(res,[.32,3.15,.3,.32],bounds=([.05,.05,.05,.01],[.95,30,20,10]),diff_step=1e-3,max_nfev=120)
    p=pack(f.x)
    sv=np.linalg.svd(f.jac,compute_uv=False)
    # Independent quadrature of external heat flux using dense solver output.
    z=d[d.day==4]; t=z.time_min.to_numpy()*60; g=z.irradiance_W_m2.to_numpy(); a=z.ambient_C.to_numpy()
    y0=np.array([z.absorber_C.iloc[0],z.water_C.iloc[0],z.absorber_C.iloc[0]])
    eta,hpw,hps,hpa,hwa,hsa=p
    def rhs(s,y):
        P,W,S=y; Ta=np.interp(s,t,a); G=np.interp(s,t,g)
        qpw=hpw*(P-W); qps=hps*(P-S)
        return np.array([eta*A*G-qpw-qps-hpa*(P-Ta),qpw-hwa*(W-Ta),qps-hsa*(S-Ta)])/C
    tt=np.arange(0,5401,1)
    yy=solve_ivp(rhs,(0,5400),y0,t_eval=tt,rtol=1e-9,atol=1e-10,max_step=30).y
    flux=eta*A*np.interp(tt,t,g)-np.array([hpa,hwa,hsa])@(yy-np.interp(tt,t,a))
    energy=float(C@(yy[:,-1]-y0))
    integral=float(np.trapezoid(flux,tt))
    test=np.sqrt(np.mean(res(f.x,(4,)).reshape(-1,2)**2,axis=0))
    row=dict(insulation_m=Lins,k_eff=keff,Rcontact_area=Rcontact,Hps=Hps,Hsa=Hsa,Hps_base=Hps_base,Hps_side=Hps_side,Hsa_base=Hsa_base,Hsa_side=Hsa_side,train_RMSE=np.sqrt(np.mean(f.fun**2)),test_absorber_RMSE=test[0],test_water_RMSE=test[1],storage_90min_C=yy[2,-1],energy_residual_J=energy-integral,relative_energy_residual=abs(energy-integral)/max(abs(integral),1),jacobian_condition=sv[0]/max(sv[-1],1e-15),eta=eta,Hpw=hpw,Hpa=hpa,Hwa=hwa,converged=f.success)
    rows.append(row);print(row,flush=True)
out=Path('thermal/results/saxena_retention');out.mkdir(parents=True,exist_ok=True)
pd.DataFrame(rows).to_csv(out/'constraints.csv',index=False)
print('Exploratory parallel base and sidewall pathways with shared lumped temperatures; equal layer thickness and contact resistance assumed; packed bed properties not independently established. Day 4 diagnostic only.')

# No refitting: use heating-calibrated parameters from rows above.
z=pd.read_csv('thermal/data/saxena_fig4a.csv')
z=z[z.time_min>=105].copy()
t=(z.time_min.to_numpy()-105)*60
obs=z.water_C.to_numpy()
rr=[]
for i,p in enumerate(rows):
    for ambient in (30,35,40):
        for S0 in (129,135.6):
            y0=[132.7,obs[0],S0]
            def cooling(s,y):
                P,W,S=y
                qpw=p['Hpw']*(P-W); qps=p['Hps']*(P-S)
                return np.array([-qpw-qps-p['Hpa']*(P-ambient),qpw-p['Hwa']*(W-ambient),qps-p['Hsa']*(S-ambient)])/C
            y=solve_ivp(cooling,(0,t[-1]),y0,t_eval=t,rtol=1e-8,atol=1e-9,max_step=60).y
            rr.append(dict(scenario=i,ambient_C=ambient,initial_storage_C=S0,water_RMSE=np.sqrt(np.mean((y[1,1:]-obs[1:])**2)),final_water_C=y[1,-1],final_storage_C=y[2,-1],peak_water_C=max(y[1])))
pd.DataFrame(rr).to_csv(out/'retention.csv',index=False)
print(pd.DataFrame(rr).describe().to_string())
print('Conditional cooling check only: assumed zero irradiance, constant ambient, initial absorber 132.7 C and storage 129/135.6 C not paired measurements. No cooling refit.')
