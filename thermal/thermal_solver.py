import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from thermal_network import rhs

def main():
    out=Path("thermal/results/b03"); out.mkdir(parents=True,exist_ok=True)
    t=np.linspace(0,7200,241)
    C=np.array([1000.,2000.,6279.,3810.4])
    p={'capacity_J_K':C.tolist(),'conductance_W_K':{'ga':2,'gw':1,'aw':4,'as':3,'ws':1,'ambient_glass':2,'ambient_absorber':1,'ambient_storage':.5},'glass_solar_area_m2':.01,'absorber_solar_area_m2':.1,'internal_radiation_area_emissivity_m2':.08,'sky_radiation_area_emissivity_m2':.1}
    def solve(p,G,y0,rtol):
        def fun(t,y):
            d,q,l=rhs(y[:4],G(t),300.,290.,p)
            return [*d,q,l]
        s=solve_ivp(fun,(t[0],t[-1]),[*y0,0.,0.],t_eval=t,rtol=rtol,atol=rtol*.01)
        assert s.success
        return s.y
    # One-node analytical limit of actual four-node RHS
    one={**p,'conductance_W_K':{k:0. for k in p['conductance_W_K']},'internal_radiation_area_emissivity_m2':0.,'sky_radiation_area_emissivity_m2':0.}
    one['conductance_W_K']['ambient_glass']=2.
    y=solve(one,lambda t:0.,[350.,300.,300.,300.],1e-10)
    analytic=300+50*np.exp(-2*t/C[0])
    err=float(np.max(abs(y[0]-analytic))); assert err<1e-5
    isolated={**p,'conductance_W_K':{k:(0. if k.startswith('ambient') else v) for k,v in p['conductance_W_K'].items()},'sky_radiation_area_emissivity_m2':0.}
    y=solve(isolated,lambda t:0.,[300.,400.,320.,350.],1e-9)
    iso=float(np.max(abs(C@(y[:4]-y[:4,0,None])))); assert iso<1e-5
    G=lambda t:800*np.sin(np.pi*t/7200)**2
    runs=[solve(p,G,[300.]*4,r) for r in [1e-4,1e-6,1e-8,1e-10]]
    errors=[float(np.max(abs(y[:4]-runs[-1][:4]))) for y in runs[:-1]]
    assert errors[-1]<1e-4 and errors[-1]<errors[0]
    y=runs[-1]
    residual=C@(y[:4]-y[:4,0,None])-y[4]+y[5]
    balance=float(np.max(abs(residual))); assert balance<1e-5
    np.savetxt(out/'temperature_profiles.csv',np.column_stack([t,y.T,residual]),delimiter=',',header='time_s,Tg_K,Ta_K,Tw_K,Ts_K,solar_J,loss_J,residual_J',comments='')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(7,4))
    for v,label in zip(y[:4],['Glass','Absorber','Cooking load','Storage']): ax.plot(t/3600,v-273.15,label=label)
    ax.set(xlabel='Time (h)',ylabel='Temperature (°C)');ax.legend();fig.tight_layout();fig.savefig(out/'temperature_profiles.svg');plt.close(fig)
    report={'status':'PASS','analytical_max_error_K':err,'isolated_max_residual_J':iso,'open_max_residual_J':balance,'rtol':[1e-4,1e-6,1e-8],'reference_rtol':1e-10,'convergence_errors_K':errors,'scope':'Synthetic parameters and forcing; numerical verification only, not experimental validation'}
    (out/'verification.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
if __name__=='__main__': main()
