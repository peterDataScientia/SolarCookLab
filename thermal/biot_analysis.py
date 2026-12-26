import csv,json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
src=Path("thermal/results/gd/material_properties_interpolated.csv")
out=Path("thermal/results/b04");out.mkdir(parents=True,exist_ok=True)
rows=list(csv.DictReader(src.open()))
assert len(rows)==68
results=[]
# Lc=V/A: broad slab, two exposed faces or one exposed face; edges neglected.
# h is an assumed effective surface coefficient, not a fitted value.
for r in rows:
 k=float(r["k_W_m_K"]);alpha=float(r["alpha_consistent_mm2_s"])*1e-6
 assert k>0 and alpha>0
 for thickness_mm in [10,20,30,50,75,100]:
  for faces in [1,2]:
   L=thickness_mm/1000/faces
   for h in [5,10,20,30,50,100]:
    bi=h*L/k
    results.append(dict(sample=r["sample"],temperature_C=float(r["temperature_C"]),thickness_mm=thickness_mm,exposed_faces=faces,Lc_m=L,h_W_m2_K=h,k_W_m_K=k,Bi=bi,criterion="PASS" if bi<.1 else "REVIEW",diffusion_timescale_s=L**2/alpha,critical_h_W_m2_K=.1*k/L))
with (out/"biot_sensitivity.csv").open("w") as f:
 w=csv.DictWriter(f,fieldnames=list(results[0]));w.writeheader();w.writerows(results)
assert len(results)==4896
summary=[]
for s in sorted({r["sample"] for r in results}):
 for faces in [1,2]:
  for d in [10,20,30,50,75,100]:
   a=[r for r in results if r["sample"]==s and r["exposed_faces"]==faces and r["thickness_mm"]==d]
   summary.append(dict(sample=s,faces=faces,thickness_mm=d,min_Bi=min(r["Bi"] for r in a),max_Bi=max(r["Bi"] for r in a),critical_h_min=min(r["critical_h_W_m2_K"] for r in a),all_pass=all(r["Bi"]<.1 for r in a)))
with (out/"biot_summary.csv").open("w") as f:
 w=csv.DictWriter(f,fieldnames=list(summary[0]));w.writeheader();w.writerows(summary)
for faces in [1,2]:
 fig,ax=plt.subplots(figsize=(7,4))
 for s in sorted({r["sample"] for r in results}):
  a=[r for r in summary if r["sample"]==s and r["faces"]==faces]
  ax.plot([r["thickness_mm"] for r in a],[r["critical_h_min"] for r in a],marker="o",label=s)
 ax.set(xlabel="Slab thickness (mm)",ylabel="Critical effective h (W/m² K)",title=f"{faces} exposed broad face(s)")
 ax.legend();fig.tight_layout();fig.savefig(out/f"critical_h_{faces}_faces.svg");plt.close(fig)
report=dict(status="PASS",cases=len(results),criterion_pass=sum(r["Bi"]<.1 for r in results),criterion_review=sum(r["Bi"]>=.1 for r in results),min_Bi=min(r["Bi"] for r in results),max_Bi=max(r["Bi"] for r in results),scope="Sensitivity screening only; assumed slab thickness and effective h, digitized/interpolated k over 20–165 C; actual geometry, contact and radiative coefficients not established. Bi<0.1 is a heuristic, not validation.",summary_50mm=[r for r in summary if r["thickness_mm"]==50])
(out/"biot_report.json").write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
