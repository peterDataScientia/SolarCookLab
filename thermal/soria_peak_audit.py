import csv,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
out=Path("thermal/results/b12t");out.mkdir(parents=True,exist_ok=True)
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
# Recover full-day forcing from original raster panels, using visually checked night intervals.
import fitz,io
from PIL import Image
d=fitz.open("thermal/data/Soria_Verdugo_2015.pdf")
forcing={}
for day,page,idx,axes,night in [
 ("June23",2,0,[(143,775,14,519,0,1000),(946,1578,36,520,15,40)],(7.5,20)),
 ("June27",3,1,[(146,778,17,523,0,1000),(949,1581,39,523,20,35)],(6.5,22))]:
 im=np.asarray(Image.open(io.BytesIO(d.extract_image(d[page].get_images(full=True)[idx][0])["image"])).convert("L"))
 for var,(x0,x1,y0,y1,v0,v1) in zip(("irradiance","ambient"),axes):
  xx=np.arange(x0+2,x1-1);vals=[]
  for x in xx:
   h=24*(x-x0)/(x1-x0)
   if var=="irradiance" and (h<=night[0] or h>=night[1]):vals.append(0.);continue
   ys=np.flatnonzero(im[y0+3:y1-2,x]<100)+y0+3
   ys=ys[ys>y0+65] if x>x1-65 else ys
   if var=="irradiance" and len(ys): ys=ys[ys<=ys.min()+3]
   vals.append(v0+(y1-np.median(ys))/(y1-y0)*(v1-v0) if len(ys) else np.nan)
  vals=np.array(vals);good=np.isfinite(vals);assert good.sum()>500
  h=24*(xx-x0)/(x1-x0)
  forcing[day,var]=(h[good],vals[good])
  print(day,var,"native peak",float(np.nanmax(vals)))
report={"source":"Soria-Verdugo 2015 equations 1-5, Table 1, published coefficients; air gap k=0.03 from air table","scope":"Full-day reproduction attempt; all nodes initially ambient. Forcing extracted at native pixel resolution, visually checked night intervals set zero, endpoints estimated from nearest interior pixels. Experimental target curves remain candidates; published simulated curves not separately extracted. No fitting.","capacities_J_K":C.tolist(),"edges_W_K":edges,"loss_W_K":loss.tolist(),"solar_effective_area_m2":solar,"days":{}}
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
for page,idx in [(2,0),(3,1),(3,0),(4,0)]:
 im=Image.open(io.BytesIO(d.extract_image(d[page].get_images(full=True)[idx][0])["image"]))
 im.save(out/f"source_{page}_{idx}.png")
for p in (1,2):
 print("SOURCE PAGE",p+1,d[p].get_text())
records=[]
for day in ("June23","June27"):
 t=np.arange(0,24.0001,1/60);g=forcing[day,"irradiance"];a=forcing[day,"ambient"]

 G=np.interp(t,*g);A=np.interp(t,*a)
 obs={v:dict(zip(*series(day,v))) for v in ("absorber","air","wood")}
 y0=np.full(5,A[0])
 def rhs(s,y):
  I=np.interp(s/3600,t,G);E=np.interp(s/3600,t,A)
  q=loss*E;q[0]+=solar*I
  return np.r_[(q-L@y[:5])/C,solar*I-np.dot(loss,y[:5]-E)]
 sec=t*3600
 sol=solve_ivp(rhs,(0,sec[-1]),np.r_[y0,0.],t_eval=sec,method="BDF",rtol=1e-8,atol=1e-9,max_step=60,jac=np.block([[M,np.zeros((5,1))],[-loss[None,:],np.zeros((1,1))]]))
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
 fig,ax=plt.subplots(4,1,figsize=(10,12))
 ax[0].plot(t,G);ax[0].set_ylabel("I (W/m2)")
 for k,v in enumerate(("absorber","air","wood"),1):
  j=("absorber","air","cork","wood","glass").index(v)
  ax[k].plot(t,sol.y[j],label="model");ax[k].scatter(*series(day,v),s=5,label="candidate");ax[k].legend();ax[k].set_ylabel(v+" (C)")
 fig.tight_layout();fig.savefig(out/f"{day}_comparison.png",dpi=160);plt.close(fig)
with (out/"profiles.csv").open("w") as f:
 w=csv.writer(f);w.writerow(["day","hour","component","observed_candidate_C","predicted_C"]);w.writerows(records)
(out/"summary.json").write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
