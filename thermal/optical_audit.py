import fitz,csv,json,re
import numpy as np
from pathlib import Path
out=Path("thermal/results/b07d1");out.mkdir(parents=True,exist_ok=True)
d=fitz.open("thermal/data/Goyal_2024.pdf")
for i in [2,3,4,5,6]:
 s=d[i].get_text()
 (out/f"source_page_{i+1}.txt").write_text(s)
 print("SOURCE PAGE",i+1,s)
rows=list(csv.DictReader(open("thermal/results/goyal_calibrated/heating.csv")))
res=[]
for a in [1,2]:
 G=np.array([float(r["value"]) for r in rows if int(r["figure"])==4+a and r["series"]=="solar_experimental"])
 W=np.array([float(r["value"]) for r in rows if int(r["figure"])==6+a and r["series"]=="water_experimental"])
 E=float(np.trapezoid(G,dx=1800))
 water=1.5*4186*(W[-1]-W[0])
 for area_name,area in [("absorber",.35**2),("glazing",.44**2)]:
  for factor in [1,2]:
   incident=E*area*factor
   absorbed=incident*.75*.82
   res.append(dict(arrangement=a,area_basis=area_name,area_m2=area,factor=factor,incident_J=incident,nominal_absorbed_J=absorbed,water_gain_J=water,water_fraction=water/absorbed,remaining_J=absorbed-water))
with (out/"optical_budget.csv").open("w") as f:
 w=csv.DictWriter(f,fieldnames=list(res[0]));w.writeheader();w.writerows(res)
for r in res:print(r)
report=dict(scope="Optical scenario audit, not a validated reflector model. Area and concentration alternatives are not interchangeable physical measurements. Remaining energy must also cover storage, pot, glass and losses. Negative remaining energy rejects that budget under the stated assumptions, unless additional energy enters.",cases=res)
(out/"audit.json").write_text(json.dumps(report,indent=2))
