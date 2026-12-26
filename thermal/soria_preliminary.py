import csv,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
p=Path("thermal/results/b104");out=Path("thermal/results/b11");out.mkdir(parents=True,exist_ok=True)
rows=list(csv.DictReader((p/"experimental_candidates.csv").open()))
# Preliminary effective three-node model, not reproduction of published five-node model.
def series(day,var):
 r=sorted((float(x["hour"]),float(x["value"])) for x in rows if x["day"]==day and x["variable"]==var)
 return np.array(r).T
def prepare(day):
 g=series(day,"irradiance");a=series(day,"ambient")
 # common daylight window, no missing irradiance interpolation across gaps
 t=np.arange(8,20.01,.25)
 assert all(np.min(abs(g[0]-x))<1e-8 for x in t), "Missing daylight irradiance"
 obs=np.array([np.interp(t,*series(day,v)) for v in ("absorber","air","wood")]).T
 mask=np.array([np.isin(t,series(day,v)[0]) for v in ("absorber","air","wood")]).T
 return t,np.interp(t,*g),np.interp(t,*a),obs,mask
def simulate(data,z):
 t,g,a,obs,mask=data
 # effective rates in h^-1; solar gain in K h^-1 per W m^-2
 s,kpa,kpw,kaw,kpe,kae,kwe,kap,kwp,kwa=np.exp(z)
 def rhs(h,y):
  P,A,W=y;E=np.interp(h,t,a);G=np.interp(h,t,g)
  return [s*G-kpa*(P-A)-kpw*(P-W)-kpe*(P-E),kap*(P-A)-kaw*(A-W)-kae*(A-E),kwp*(P-W)+kwa*(A-W)-kwe*(W-E)]
 sol=solve_ivp(rhs,(t[0],t[-1]),obs[0],t_eval=t,rtol=1e-6,atol=1e-7,max_step=.125)
 assert sol.success
 return sol.y.T
train=prepare("June23");test=prepare("June27")
def residual(z):
 return (simulate(train,z)-train[3])[train[4]]
fit=least_squares(residual,np.log([.15,1,.2,.2,.5,.5,.2,1,.1,.1]),bounds=(np.log([.001]+[.001]*9),np.log([2]+[30]*9)),max_nfev=150)
report={"scope":"Preliminary effective-rate model only; no physical parameter identification, energy conservation claim, or formal validation. Candidate curves not visually verified. Initial temperatures taken from each day; fit June23 only. Missing observed targets excluded from metrics.","fit_success":bool(fit.success),"rates":np.exp(fit.x).tolist(),"days":{}}
records=[]
for day,data in [("June23",train),("June27",test)]:
 pred=simulate(data,fit.x);t,g,a,obs,mask=data
 report["days"][day]={}
 for j,v in enumerate(("absorber","air","wood")):
  e=(pred[:,j]-obs[:,j])[mask[:,j]]
  report["days"][day][v]={"RMSE_C":float(np.sqrt(np.mean(e**2))),"MAE_C":float(np.mean(abs(e))),"n":len(e)}
  for i,h in enumerate(t):records.append([day,h,v,g[i],a[i],obs[i,j] if mask[i,j] else "",pred[i,j]])
with (out/"profiles.csv").open("w") as f:
 w=csv.writer(f);w.writerow(["day","hour","component","irradiance_W_m2","ambient_C","observed_candidate_C","predicted_C"]);w.writerows(records)
(out/"summary.json").write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
