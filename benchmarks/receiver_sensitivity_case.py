from pathlib import Path
import json
import pandas as pd
from solarcooklab.receiver_sensitivity import sensitivity
from solarcooklab.figures import receiver_sensitivity_plot,figure_zip
root=Path("results/receiver_sensitivity");root.mkdir(parents=True,exist_ok=True)
r=sensitivity()
(root/"report.json").write_text(json.dumps(r,indent=2,allow_nan=False))
pd.DataFrame(r["rows"]).to_csv(root/"sensitivity.csv",index=False)
for name,c in r["cases"].items(): pd.DataFrame(c["series"]).to_csv(root/f"{name}.csv",index=False)
(root/"figures.zip").write_bytes(figure_zip({name:receiver_sensitivity_plot(r,name) for name in ("potatoes","rice")}))
print("RECEIVER_SENSITIVITY="+json.dumps({k:v for k,v in r.items() if k!="cases"},allow_nan=False))
