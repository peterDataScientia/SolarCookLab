"""Mass-coordinate finite-volume model, temperature-dependent properties.
Quasi-static expansion at fixed area; no mechanical work or lateral losses.
Optional removal at first boiling; exposed footprint then charges storage.
Removed water energy is retained only as an accounting ledger, not a coupled load.
"""
import sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import lil_matrix
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"models/materials"))
sys.path.insert(0,str(ROOT/"models/verma2022/model"))
from temperature_properties import Material
from solar_box_model import SolarBoxCookerModel

def simulate(sample="US",scenario="original",m=15,n=40,f=.2,fn=.2,room_temperature=20.,weather_fn=None,boiling_C=100.,initial_C=34.1022,night_water_C=25.,low_temperature_floor=None,area=.16,charge_at_end=False,night_loss_W_K=0.,night_ambient_fn=None,remove_vessel=True,property_scales=None):
    mat=Material(sample,scenario=scenario,room_temperature=room_temperature)
    for name, scale in (property_scales or {}).items():
        if name not in mat.points or not np.isfinite(scale) or scale<=0: raise ValueError('Invalid property scale')
        mat.points[name]=[(t,v*scale) for t,v in mat.points[name]]
    if low_temperature_floor is not None:
        for name, points in mat.points.items():
            if low_temperature_floor < points[0][0]:
                mat.points[name]=[(low_temperature_floor,points[0][1])]+points
    A=area; Cf=8372.; h=7.; H=5.04; hvf=55.; hp=192500.; dm=m/n
    weather=weather_fn if weather_fn is not None else SolarBoxCookerModel().weather
    def prop(name,T):
        p=np.array(mat.points[name])
        if np.min(T)<p[0,0] or np.max(T)>p[-1,0]:
            raise ValueError(f"{name} outside data range")
        return np.interp(T,p[:,0],p[:,1])
    def enthalpy(T):
        p=np.array(mat.points["cp"]); t=p[:,0]; c=p[:,1]
        E=np.r_[0,np.cumsum(np.diff(t)*(c[:-1]+c[1:])/2)]
        i=np.clip(np.searchsorted(t,T,side="right")-1,0,len(t)-2)
        d=T-t[i]
        return E[i]+c[i]*d+.5*(c[i+1]-c[i])/(t[i+1]-t[i])*d*d
    def storage(T):
        k=prop("k",T); dx=dm/(A*prop("rho",T)); C=dm*prop("cp",T)
        R=dx/(2*k)
        q=A*np.diff(T)/(R[:-1]+R[1:])
        d=np.zeros(n); d[:-1]+=q; d[1:]-=q
        return d,C,R,dx
    def day(t,y,active_f=f):
        T=y[:n]; Tf=y[n]; I,Ta=weather(t)
        d,C,R,dx=storage(T); hs=1/(1/hp+R[0])
        M=np.array([[h+H,-h*active_f,-h*(1-active_f)],[-h,h+hvf,0],[-h,0,h+hs]])
        air,tv,tp=np.linalg.solve(M,[H*Ta,I+hvf*Tf,I+hs*T[0]])
        d[0]+=hs*(1-active_f)*A*(tp-T[0])
        return np.r_[d/C,hvf*active_f*A*(tv-Tf)/Cf,A*(I-H*(air-Ta))]
    def night(t,y):
        d,C,R,dx=storage(y[:n]); q=fn*A*(y[0]-y[n])/(1/hp+R[0]+1/hvf)
        d[0]-=q
        Ta=night_ambient_fn(t) if night_ambient_fn is not None else night_water_C
        loss=night_loss_W_K*(y[0]-Ta)
        d[0]-=loss
        return np.r_[d/C,q/Cf,loss]
    def boil(t,y): return y[n]-boiling_C
    boil.direction=1
    def sparsity(extra):
        S=lil_matrix((n+extra,n+extra),dtype=int)
        for i in range(n): S[i,max(0,i-1):min(n,i+2)]=1
        S[0,n]=1; S[n,0]=1; S[n,n]=1
        if extra==2: S[n+1,0]=1; S[n+1,n]=1
        return S.tocsr()
    opts=dict(method="BDF",rtol=1e-8,atol=1e-8,max_step=60,events=boil)
    boil.terminal=remove_vessel
    s=solve_ivp(day,[0,36000],np.r_[np.full(n+1,initial_C),0.],dense_output=True,jac_sparsity=sparsity(2),**opts)
    if not s.success: raise RuntimeError(s.message)
    day_min=s.t_events[0][0]/60 if len(s.t_events[0]) else np.inf
    times=np.arange(0,36001,30)
    if remove_vessel and len(s.t_events[0]) and s.t[-1]<36000:
        cut=s.t[-1]
        postopts={k:v for k,v in opts.items() if k!="events"}
        p=solve_ivp(lambda t,y:day(t,y,0.),[cut,36000],s.y[:,-1],dense_output=True,jac_sparsity=sparsity(2),**postopts)
        if not p.success: raise RuntimeError(p.message)
        yy=np.column_stack((s.sol(times[times<=cut]),p.sol(times[times>cut])))
    else:
        yy=s.sol(times)
    i=np.argmax(yy[:n].mean(axis=0)); peak=yy[:n,i].mean(); T=yy[:n,-1] if charge_at_end else yy[:n,i]
    boil.terminal=False
    err=np.max(np.abs(dm*(enthalpy(yy[:n])-enthalpy(initial_C)).sum(axis=0)+Cf*(yy[n]-initial_C)-yy[n+1]))
    z=solve_ivp(night,[0,36000],np.r_[T,night_water_C,0.],jac_sparsity=sparsity(2),**opts)
    if not z.success: raise RuntimeError(z.message)
    en=dm*enthalpy(z.y[:n]).sum(axis=0)+Cf*z.y[n]+z.y[n+1]
    return dict(night_loss_W_K=night_loss_W_K,night_heat_loss_J=z.y[n+1,-1],sample=sample,scenario=scenario,n=n,day_min=day_min,peak_mean_C=peak,discharge_start_C=T.mean(),night_min=z.t_events[0][0]/60 if len(z.t_events[0]) else np.inf,peak_thickness_m=storage(T)[3].sum(),day_energy_residual_J=err,night_energy_residual_J=np.max(np.abs(en-en[0])))
