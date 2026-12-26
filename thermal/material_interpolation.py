import csv,json
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator
p=Path("thermal/results/gd")
rows=list(csv.DictReader((p/"vector_properties.csv").open()))
out=[]
audit=[]
for s in sorted({r["sample"] for r in rows}):
 a=sorted([r for r in rows if r["sample"]==s],key=lambda r:float(r["temperature_C"]))
 t=np.array([float(r["temperature_C"]) for r in a])
 assert len(t)==4 and np.all(np.diff(t)>0)
 fields=["density_kg_m3","Cv_MJ_m3_K","k_W_m_K","alpha_mm2_s"]
 fs={}
 for f in fields:
  y=np.array([float(r[f]) for r in a]); assert np.all(y>0)
  fs[f]=PchipInterpolator(t,y,extrapolate=False)
  assert np.allclose(fs[f](t),y)
  for i in [1,2]:
   keep=np.arange(len(t))!=i
   pred=float(PchipInterpolator(t[keep],y[keep],extrapolate=False)(t[i]))
   audit.append(dict(sample=s,property=f,held_out_C=float(t[i]),relative_error_pct=100*(pred-y[i])/y[i]))
 for x in sorted(set(np.arange(20,166,10).tolist()+t.tolist())):
  rho,cv,k,alpha=[float(fs[f](x)) for f in fields]
  assert min(rho,cv,k,alpha)>0
  out.append(dict(sample=s,temperature_C=x,density_kg_m3=rho,cp_J_kg_K=cv*1e6/rho,k_W_m_K=k,Cv_MJ_m3_K=cv,alpha_consistent_mm2_s=k/cv,alpha_interpolated_mm2_s=alpha,closure_error_pct=100*(k-cv*alpha)/k,source="digitized knot" if x in t else "PCHIP interpolation"))
with (p/"material_properties_interpolated.csv").open("w") as h:
 w=csv.DictWriter(h,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
(p/"interpolation_audit.json").write_text(json.dumps(dict(domain_C=[20,165],rows=len(out),max_abs_closure_pct=max(abs(r["closure_error_pct"]) for r in out),internal_holdout=audit,warning="Internal interpolation test only; no independent experimental validation; no extrapolation"),indent=2))
print((p/"interpolation_audit.json").read_text())
assert max(abs(r["closure_error_pct"]) for r in out)<2
