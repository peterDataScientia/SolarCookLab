import numpy as np
from scipy.integrate import solve_ivp
from pathlib import Path
import json
def solve(n, insulated=False):
    L=.05;k=2.;cv=2e6;dx=L/n
    x=(np.arange(n)+.5)*dx
    t=np.linspace(0,1800,181)
    initial=300+20*np.sin(np.pi*x/L)
    def fun(t,y):
        T=y[:n]
        q=np.zeros(n+1)
        q[1:n]=-k*np.diff(T)/dx
        if not insulated:
            q[0]=k*(300-T[0])/(dx/2)
            q[-1]=k*(T[-1]-300)/(dx/2)
        return np.r_[(q[:-1]-q[1:])/(cv*dx),q[0]-q[-1]]
    s=solve_ivp(fun,(0,t[-1]),np.r_[initial,0.],t_eval=t,method="BDF",rtol=1e-10,atol=1e-9)
    assert s.success
    T=s.y[:n]
    exact=300+20*np.sin(np.pi*x[:,None]/L)*np.exp(-k/cv*(np.pi/L)**2*t)
    residual=cv*dx*np.sum(T-initial[:,None],axis=0)-s.y[-1]
    return x,t,T,float(np.max(abs(T-exact))),float(np.max(abs(residual)))
def main():
    out=Path("thermal/results/b05");out.mkdir(parents=True,exist_ok=True)
    ns=[10,20,40,80];errors=[];balances=[]
    for n in ns:
        x,t,T,e,b=solve(n);errors.append(e);balances.append(b)
    orders=np.log2(np.array(errors[:-1])/errors[1:])
    assert min(orders)>1.8 and errors[-1]<.01
    _,_,_,_,iso=solve(40,True)
    assert max(balances+[iso])<1e-4
    np.savetxt(out/"temperature_field.csv",np.column_stack([t,T.T]),delimiter=",",header="time_s,"+",".join(f"x_{v:.8f}_m" for v in x),comments="")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots()
    im=ax.pcolormesh(t/60,x*1000,T-273.15,shading="auto")
    ax.set(xlabel="Time (min)",ylabel="Depth (mm)")
    fig.colorbar(im,ax=ax,label="Temperature (°C)")
    fig.tight_layout();fig.savefig(out/"temperature_field.svg");plt.close(fig)
    report=dict(status="PASS",cells=ns,max_errors_K=errors,observed_orders=orders.tolist(),energy_residual_J_m2=balances,insulated_residual_J_m2=iso,scope="Standalone slab, synthetic constant properties, fixed temperature boundaries; no coupled cooker or experimental validation")
    (out/"verification.json").write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
if __name__=="__main__":main()
