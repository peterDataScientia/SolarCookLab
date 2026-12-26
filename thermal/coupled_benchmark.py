import csv,json,itertools
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
out=Path("thermal/results/b07c");out.mkdir(parents=True,exist_ok=True)
obs=list(csv.DictReader(open("thermal/results/goyal_calibrated/heating.csv")))
weather=list(csv.DictReader(open("thermal/results/b07b/weather.csv")))
sigma=5.670374419e-8
# Reported marble mass, cp, conductivity; nominal thickness from geometry.
# Effective area preserves reported mass at reported density.
m,cp,k,rho,L=4.33,880.,2.94,2711.,.05
A=m/(rho*L); Ag=.44**2; Aa=.35**2
# Glass and copper capacities estimated using nominal handbook properties.
C=np.array([Ag*.005*2500*750,Aa*.0004*8960*385,1.5*4186])
t=np.arange(6)*1800.
results=[];profiles=[]
for arrangement in (1,2):
 G=np.array([float(r["value"]) for r in obs if int(r["figure"])==4+arrangement and r["series"]=="solar_experimental"])
 W=np.array([float(r["value"]) for r in obs if int(r["figure"])==6+arrangement and r["series"]=="water_experimental"])
 day="2022110"+str(3+arrangement)
 met=[r for r in weather if r["utc"].startswith(day)]
 # Approximate mean solar time UTC+longitude/15; equation of time sensitivity.
 for shift,solar_factor,Kaw,Kas,Kws,Uloss in itertools.product((0.,.27),(1.,2.),(2.,6.),(1.,5.),(.5,2.),(.5,2.)):
  for n in (20,40):
   dx=L/n; cs=m*cp/n
   def rhs(s,y):
    g,a,w=y[:3]; z=y[3:3+n]
    hour=10+s/3600-74.9541/15-shift
    Ta=np.interp(hour,np.arange(24),[float(r["T2M"])+273.15 for r in met])
    wind=np.interp(hour,np.arange(24),[float(r["WS2M"]) for r in met])
    lw=np.interp(hour,np.arange(24),[float(r["ALLSKY_SFC_LW_DWN"]) for r in met])
    I=np.interp(s,t,G)
    # Effective conductances are scenario assumptions, not fitted or measured.
    q=np.zeros(3+n)
    solar=I*solar_factor*Aa*.75*.82
    q[1]+=solar
    def exchange(i,j,f):q[i]-=f;q[j]+=f
    exchange(1,0,8*Aa*(a-g)+.8*sigma*Aa*(a**4-g**4))
    exchange(1,2,Kaw*(a-w))
    exchange(1,3,(a-z[0])/(1/Kas+dx/(2*k*A)))
    exchange(2,3+n-1,(w-z[-1])/(1/Kws+dx/(2*k*A)))
    for j in range(n-1):exchange(3+j,4+j,k*A/dx*(z[j]-z[j+1]))
    loss=Ag*((5.7+3.8*wind)*(g-Ta)+.8*(sigma*g**4-lw))+Uloss*(a-Ta)
    q[0]-=Ag*((5.7+3.8*wind)*(g-Ta)+.8*(sigma*g**4-lw));q[1]-=Uloss*(a-Ta)
    return np.r_[q[:3]/C,q[3:]/cs,solar-loss]
   y0=np.r_[np.full(3+n,307.),0.]
   sol=solve_ivp(rhs,(0,t[-1]),y0,t_eval=t,method="BDF",rtol=1e-7,atol=1e-8)
   assert sol.success
   energy=C@(sol.y[:3]-307)+cs*np.sum(sol.y[3:3+n]-307,axis=0)
   residual=float(np.max(np.abs(energy-sol.y[-1])))
   assert residual<.1
   pred=sol.y[2]
   row=dict(arrangement=arrangement,solar_time_shift_h=shift,solar_factor=solar_factor,Kaw_W_K=Kaw,Kas_W_K=Kas,Kws_W_K=Kws,Uloss_W_K=Uloss,cells=n,rmse_K=float(np.sqrt(np.mean((pred-W)**2))),final_water_K=float(pred[-1]),final_storage_K=float(np.mean(sol.y[3:3+n,-1])),energy_residual_J=residual,boiling_flag=bool(np.max(pred)>=373.15))
   results.append(row)
   if n==40:
    for j in range(6):profiles.append(dict(**row,solar_time_h=10+j*.5,observed_water_K=W[j],predicted_water_K=pred[j],glass_K=sol.y[0,j],absorber_K=sol.y[1,j],storage_mean_K=np.mean(sol.y[3:3+n,j])))
for name,rows in [("scenarios",results),("profiles",profiles)]:
 with (out/(name+".csv")).open("w") as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
summary={"scope":"Conditional reduced-order benchmark using digitized experimental irradiance and NASA weather. Effective conductances, optical interpretation, geometry simplifications and handbook capacities are assumptions; not independent validation. Both arrangements use same topology; sheet-specific physics not resolved. No boiling model; flagged cases not physically interpretable above boiling.","scenarios":len(results),"max_energy_residual_J":max(r["energy_residual_J"] for r in results),"max_grid_final_water_difference_K":max(abs(results[i]["final_water_K"]-results[i+1]["final_water_K"]) for i in range(0,len(results),2))}
for a in (1,2):
 rows=[r for r in results if r["arrangement"]==a and r["cells"]==40 and not r["boiling_flag"]]
 summary[str(a)]={"nonboiling_cases":len(rows),"rmse_range_K":[min(r["rmse_K"] for r in rows),max(r["rmse_K"] for r in rows)] if rows else None}
 p=[r for r in profiles if r["arrangement"]==a and not r["boiling_flag"]]
 if p:
  times=sorted({r["solar_time_h"] for r in p})
  plt.figure();plt.fill_between(times,[min(r["predicted_water_K"] for r in p if r["solar_time_h"]==x) for x in times],[max(r["predicted_water_K"] for r in p if r["solar_time_h"]==x) for x in times],alpha=.3,label="Scenario envelope")
  plt.plot(times,[next(r["observed_water_K"] for r in p if r["solar_time_h"]==x) for x in times],"ko-",label="Digitized experiment")
  plt.xlabel("Solar time (h)");plt.ylabel("Water temperature (K)");plt.legend();plt.tight_layout();plt.savefig(out/f"arrangement_{a}.svg");plt.close()
(out/"summary.json").write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
