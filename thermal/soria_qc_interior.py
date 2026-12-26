import csv,json
from pathlib import Path
import numpy as np
p=Path("thermal/results/b104");out=Path("thermal/results/b104");out.mkdir(parents=True,exist_ok=True)
rows=list(csv.DictReader((p/"experimental_candidates.csv").open()))
audit=[];flagged=[]
for day in ("June23","June27"):
 for var in ("irradiance","ambient","absorber","air","wood"):
  rr=sorted([r for r in rows if r["day"]==day and r["variable"]==var],key=lambda r:float(r["hour"]))
  t=np.array([float(r["hour"]) for r in rr]);v=np.array([float(r["value"]) for r in rr])
  missing=sorted(set(np.arange(.75,23.5,.25))-set(t))
  jumps=np.abs(np.diff(v));threshold={"irradiance":350,"ambient":5,"absorber":20,"air":15,"wood":8}[var]
  for i in np.where(jumps>threshold)[0]:
   flagged.append(dict(day=day,variable=var,hour=float(t[i+1]),jump=float(jumps[i]),reason="large adjacent change; inspect original curve, not automatic rejection"))
  audit.append(dict(day=day,variable=var,n=len(rr),missing_hours=missing,max_step=float(max(jumps)),finite=bool(np.isfinite(v).all()),unique=bool(len(set(t))==len(t))))
report=dict(status="REVIEW_REQUIRED",scope="Automated screening only; thresholds are provisional and not source-derived. Visual overlay review and independent axis confirmation remain mandatory.",panels=audit,flags=flagged,rows=len(rows))
(out/"qc.json").write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
