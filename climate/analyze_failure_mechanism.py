import pandas as pd
import numpy as np
from pathlib import Path
p=Path("climate/results/annual");o=p/"analysis"
a=pd.read_csv(p/"annual_master.csv")
a["success"]=a.day_boiled & a.night_boiled
v=a[a.candidate==2].copy()
v["failure_type"]=np.select([~v.day_boiled & ~v.night_boiled,~v.day_boiled,~v.night_boiled],["both","day_only","night_only"],default="none")
print(v.failure_type.value_counts())
s=v.groupby("failure_type")[["discharge_start_C","peak_mean_C","night_heat_loss_J"]].agg(["count","min","median","max","mean"])
s.to_csv(o/"failure_mechanism.csv");print(s.to_string())
wide=a.pivot(index="date",columns="candidate",values="success")
assert wide.shape==(1825,10)
out=[]
for i in wide:
    x=wide[2];y=wide[i]
    out.append(dict(candidate=i,both_success=int((x&y).sum()),reference_only=int((x&~y).sum()),alternative_only=int((~x&y).sum()),both_fail=int((~x&~y).sum())))
pd.DataFrame(out).to_csv(o/"paired_material_comparison.csv",index=False);print(pd.DataFrame(out).to_string(index=False))
print("MECHANISM PASS")
