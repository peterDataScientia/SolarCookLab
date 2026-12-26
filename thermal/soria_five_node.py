import csv,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
out=Path("thermal/results/b12");out.mkdir(parents=True,exist_ok=True)
rows=list(csv.DictReader(open("thermal/results/b104/experimental_candidates.csv")))
C=np.array([5.6*445,.13*1000,.91*1800,10.2*1250,1.66*750])
Ap,Ac,Aw,Ag=.24,1.27,1.27,.37
hp,hi,he=12.,3.,4.5
edges=[(0,1,hp*Ap),(0,2,50*Ap/.003),(1,2,hi*(Ac-Ap)),(1,4,hi*Ag),(2,3,.04*Ac/.004)]
loss=np.array([0,0,0,Aw/(.015/.15+1/he),Ag/(2*.003/1.4+.01/.03+1/he)])
solar=.9**2*.8*Ag
L=np.diag(loss)
for i,j,k in edges:
 L[i,i]+=k;L[j,j]+=k;L[i,j]-=k;L[j,i]-=k
M=-L/C[:,None]
def series(day,var):
 return np.array(sorted((float(r["hour"]),float(r["value"])) for r in rows if r["day"]==day and r["variable"]==var)).T
report={"source":"Soria-Verdugo 2015 equations 1-5, Table 1, published coefficients; air gap k=0.03 from air table","scope":"Daylight-only reproduction attempt, not full-day published initialization; digitized candidate curves not visually verified. Cork and glass initial temperatures assumed ambient at 08:00; measured candidate temperatures initialize other nodes. No fitting.","capacities_J_K":C.tolist(),"edges_W_K":edges,"loss_W_K":loss.tolist(),"solar_effective_area_m2":solar,"days":{}}
records=[]
for day in ("June23","June27"):
 t=np.arange(8,20.01,.25);g=series(day,"irradiance");a=series(day,"ambient")
 assert np.isin(t,g[0]).all() and np.isin(t,a[0]).all()
 G=np.interp(t,*g);A=np.interp(t,*a)
 obs={v:dict(zip(*series(day,v))) for v in ("absorber","air","wood")}
 y0=np.array([obs["absorber"][8],obs["air"][8],A[0],obs["wood"][8],A[0]])
 def rhs(s,y):
  I=np.interp(s/3600+8,t,G);E=np.interp(s/3600+8,t,A)
  q=loss*E;q[0]+=solar*I
  return np.r_[(q-L@y[:5])/C,solar*I-np.dot(loss,y[:5]-E)]
 sec=(t-8)*3600
 sol=solve_ivp(rhs,(0,sec[-1]),np.r_[y0,0.],t_eval=sec,method="BDF",rtol=1e-8,atol=1e-9,max_step=60)
 assert sol.success
 # Independent piecewise-linear forcing matrix exponential solution.
 Z=np.zeros((7,7));Z[:5,:5]=M;Z[:5,5]=loss/C;Z[0,6]=solar/C[0]
 pred=[y0]
 for i in range(len(t)-1):
  dt=sec[i+1]-sec[i];B=np.zeros((8,8));B[:7,:7]=Z;B[5,7]=(A[i+1]-A[i])/dt;B[6,7]=(G[i+1]-G[i])/dt
  pred.append((expm(B*dt)@np.r_[pred[-1],A[i],G[i],1])[:5])
 pred=np.array(pred)
 result={"max_solver_difference_K":float(np.max(abs(pred-sol.y[:5].T))),"max_energy_residual_J":float(np.max(abs(C@(sol.y[:5]-y0[:,None])-sol.y[5]))),"metrics":{}}
 for j,v in enumerate(("absorber","air","cork","wood","glass")):
  for i,h in enumerate(t):records.append([day,h,v,obs.get(v,{}).get(h,""),sol.y[j,i]])
  if v in obs:
   e=np.array([sol.y[j,i]-obs[v][h] for i,h in enumerate(t) if h in obs[v]])
   result["metrics"][v]={"RMSE_C":float(np.sqrt(np.mean(e**2))),"MAE_C":float(np.mean(abs(e))),"n":len(e)}
 report["days"][day]=result
with (out/"profiles.csv").open("w") as f:
 w=csv.writer(f);w.writerow(["day","hour","component","observed_candidate_C","predicted_C"]);w.writerows(records)
(out/"summary.json").write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
