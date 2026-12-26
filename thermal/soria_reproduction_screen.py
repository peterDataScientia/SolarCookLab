import csv,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
out=Path("thermal/results/b12s");out.mkdir(parents=True,exist_ok=True)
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
   vals.append(v0+(y1-np.median(ys))/(y1-y0)*(v1-v0) if len(ys) else np.nan)
  vals=np.array(vals);good=np.isfinite(vals);assert good.sum()>500
  h=24*(xx-x0)/(x1-x0)
  forcing[day,var]=(h[good],vals[good])
  print(day,var,"native min/max",float(np.nanmin(vals)),float(np.nanmax(vals)))
report={"source":"Soria-Verdugo 2015 equations 1-5, Table 1, published coefficients; air gap k=0.03 from air table","scope":"Full-day reproduction attempt; all nodes initially ambient. Forcing extracted at native pixel resolution, visually checked night intervals set zero, endpoints estimated from nearest interior pixels. Experimental target curves remain candidates; approximate visually read published model landmarks used for screening only. No fitting.","capacities_J_K":C.tolist(),"edges_W_K":edges,"loss_W_K":loss.tolist(),"solar_effective_area_m2":solar,"days":{}}
# Approximate published dashed-curve landmarks read visually at 4-hour intervals.
# These are screening references, not precision digitization.
landmarks={"June23":{"absorber":[22,18,17,106,124,38,25],"air":[23,20,17,76,91,35,26],"wood":[23,21,18,36,48,38,28]},"June27":{"absorber":[27,19,23,62,83,43,23],"air":[28,21,23,52,65,39,25],"wood":[28,23,23,31,41,35,25]}}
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
 result_peaks={v:float(sol.y[j].max()) for j,v in enumerate(("absorber","air","cork","wood","glass"))}
 # Independent piecewise-linear forcing matrix exponential solution.
 Z=np.zeros((7,7));Z[:5,:5]=M;Z[:5,5]=loss/C;Z[0,6]=solar/C[0]
 pred=[y0]
 for i in range(len(t)-1):
  dt=sec[i+1]-sec[i];B=np.zeros((8,8));B[:7,:7]=Z;B[5,7]=(A[i+1]-A[i])/dt;B[6,7]=(G[i+1]-G[i])/dt
  pred.append((expm(B*dt)@np.r_[pred[-1],A[i],G[i],1])[:5])
 pred=np.array(pred)
 result={"max_solver_difference_K":float(np.max(abs(pred-sol.y[:5].T))),"max_energy_residual_J":float(np.max(abs(C@(sol.y[:5]-y0[:,None])-sol.y[5]))),"metrics":{},"predicted_peaks_C":result_peaks,"forcing_peak_W_m2":float(G.max()),"published_landmark_screen":{}}
 for j,v in enumerate(("absorber","air","cork","wood","glass")):
  for i,h in enumerate(t):records.append([day,h,v,obs.get(v,{}).get(h,""),sol.y[j,i]])
  if v in obs:
   ref=np.array(landmarks[day][v]); pp=np.interp(np.arange(0,25,4),t,sol.y[j]);result["published_landmark_screen"][v]={"reference_approx_C":ref.tolist(),"predicted_C":pp.tolist(),"RMSE_C":float(np.sqrt(np.mean((pp-ref)**2)))}
   e=np.array([sol.y[j,i]-obs[v][h] for i,h in enumerate(t) if h in obs[v]])
   result["metrics"][v]={"RMSE_C":float(np.sqrt(np.mean(e**2))),"MAE_C":float(np.mean(abs(e))),"n":len(e)}
 report["days"][day]=result
with (out/"profiles.csv").open("w") as f:
 w=csv.writer(f);w.writerow(["day","hour","component","observed_candidate_C","predicted_C"]);w.writerows(records)
(out/"summary.json").write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
