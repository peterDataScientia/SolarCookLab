import csv,json
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
def main():
    rows=list(csv.DictReader(open("thermal/results/gd/vector_properties.csv")))
    out=Path("thermal/results/b06");out.mkdir(parents=True,exist_ok=True)
    reports=[];profiles=[]
    t=np.linspace(0,7200,241);L=.05;h=20.
    fig,ax=plt.subplots(figsize=(7,4))
    for sample in sorted({r["sample"] for r in rows}):
        a=sorted([r for r in rows if r["sample"]==sample],key=lambda r:float(r["temperature_C"]))
        knots=np.array([float(r["temperature_C"]) for r in a])
        cv=PchipInterpolator(knots,[float(r["Cv_MJ_m3_K"])*1e6 for r in a],extrapolate=False)
        k=PchipInterpolator(knots,[float(r["k_W_m_K"]) for r in a],extrapolate=False)
        H=cv.antiderivative();base=float(H(20));hi=float(H(165)-base)
        def temp(E):
            if np.any(E<0) or np.any(E>hi): raise ValueError("Enthalpy outside measured domain")
            return np.array([brentq(lambda T:float(H(T)-base-e),20,165,xtol=1e-10) for e in E])
        def run(n,isolated=False):
            dx=L/n;x=(np.arange(n)+.5)*dx
            initial=60+10*np.sin(np.pi*x/L) if isolated else np.full(n,30.)
            E0=H(initial)-base
            def fun(time,y):
                T=temp(y[:n]);ks=k(T);q=np.zeros(n+1)
                q[1:n]=-2*ks[:-1]*ks[1:]/(ks[:-1]+ks[1:])*np.diff(T)/dx
                if not isolated:
                    env=140. if time<3600 else 30.
                    q[0]=(env-T[0])/(1/h+dx/(2*ks[0]))
                    q[-1]=(T[-1]-30)/(1/h+dx/(2*ks[-1]))
                return np.r_[(q[:-1]-q[1:])/dx,q[0]-q[-1]]
            s=solve_ivp(fun,(0,t[-1]),np.r_[E0,0.],t_eval=t,method="BDF",rtol=1e-8,atol=1e-4,max_step=60)
            assert s.success
            T=np.column_stack([temp(e) for e in s.y[:n].T])
            balance=float(np.max(abs(dx*np.sum(s.y[:n]-E0[:,None],axis=0)-s.y[-1])))
            assert balance<.01
            return T,balance
        runs=[run(n) for n in [10,20,40,80]]
        _,iso=run(20,True)
        means=[v.mean(axis=0) for v,b in runs]
        errors=[float(np.max(abs(v-means[-1]))) for v in means[:-1]]
        assert errors[-1]<errors[0] and errors[-1]<.1
        T,b=runs[-1];ax.plot(t/3600,T.mean(axis=0),label=sample)
        for i,time in enumerate(t):
            profiles.append(dict(sample=sample,time_s=time,mean_C=float(T[:,i].mean()),front_cell_C=float(T[0,i]),back_cell_C=float(T[-1,i]),gradient_range_K=float(np.ptp(T[:,i]))))
        reports.append(dict(sample=sample,mean_temperature_errors_K=errors,max_energy_residual_J_m2=max(b for _,b in runs),isolated_residual_J_m2=iso,max_internal_range_K=float(np.max(np.ptp(T,axis=0))),min_C=float(T.min()),max_C=float(T.max())))
    ax.set(xlabel="Time (h)",ylabel="Mean storage temperature (°C)");ax.legend();fig.tight_layout();fig.savefig(out/"mean_temperature.svg");plt.close(fig)
    with (out/"profiles.csv").open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(profiles[0]));w.writeheader();w.writerows(profiles)
    report=dict(status="PASS",materials=reports,mesh_cells=[10,20,40,80],scope="Standalone slab with digitized temperature-dependent properties; synthetic 140 C charging and 30 C discharging environments, h=20 W/m2K, thickness 50 mm; no experimental validation or cooker coupling")
    (out/"verification.json").write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
if __name__=="__main__":main()
