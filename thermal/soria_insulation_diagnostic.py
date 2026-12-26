import csv,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
out=Path("thermal/results/b12v");out.mkdir(parents=True,exist_ok=True)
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

# Diagnostic alternatives only; literal published case remains the baseline.
# Fixed physical alternatives, not fitted to temperature curves.
# Half-layer resistance from cork midpoint to wood inner surface.
cases={"published":(4000,12.7),"cork_only":(2.4,12.7),"series_full_cork_wood":(2.4,1.27/(.004/.04+.015/.15)),"series_half_cork_wood":(2.4,1.27/(.004/(2*.04)+.015/(2*.15))),"cork_thickness_40mm_hypothesis":(.04*.24/.04,.04*1.27/.04)}
# 40 mm is a hypothetical thickness, not a verified source correction.

results={}
for name,(pac,cw) in cases.items():
 L=np.diag(loss)
 for i,j,k in [(0,1,hp*Ap),(0,2,pac),(1,2,hi*(Ac-Ap)),(1,4,hi*Ag),(2,3,cw)]:
  L[i,i]+=k;L[j,j]+=k;L[i,j]-=k;L[j,i]-=k
 M=-L/C[:,None]
 results[name]={}
 for day in ("June23","June27"):
  t=np.arange(1441)/60;G=np.interp(t,*forcing[day,"irradiance"]);A=np.interp(t,*forcing[day,"ambient"])
  def rhs(s,y):
   q=loss*np.interp(s/3600,t,A);q[0]+=solar*np.interp(s/3600,t,G)
   return M@y+q/C
  sol=solve_ivp(rhs,(0,86400),np.full(5,A[0]),t_eval=t*3600,method="BDF",jac=M,rtol=1e-8,atol=1e-9,max_step=60)
  assert sol.success
  result={"peaks_C":dict(zip(("absorber","air","cork","wood","glass"),sol.y.max(axis=1).tolist())),"max_absorber_cork_difference_C":float(np.max(abs(sol.y[0]-sol.y[2]))),"candidate_RMSE_C":{}}
  for j,v in [(0,"absorber"),(1,"air"),(3,"wood")]:
   h,y=series(day,v);result["candidate_RMSE_C"][v]=float(np.sqrt(np.mean((np.interp(h,t,sol.y[j])-y)**2)))
  results[name][day]=result
(out/"diagnostic.json").write_text(json.dumps(results,indent=2));print(json.dumps(results,indent=2))
