from pathlib import Path
import json
import pandas as pd
from solarcooklab.receiver_identifiability import characterize
from solarcooklab.figures import receiver_identifiability_plot,figure_zip
root=Path("results/receiver_identifiability");root.mkdir(parents=True,exist_ok=True)
r=characterize()
(root/"report.json").write_text(json.dumps(r,indent=2,allow_nan=False))
pd.DataFrame(r["rows"]).to_csv(root/"scenarios.csv",index=False)
pd.DataFrame(r["jacobian_rows"]).to_csv(root/"scaled_jacobian.csv",index=False)
(root/"figures.zip").write_bytes(figure_zip({"singular_values":receiver_identifiability_plot(r)}))
print("RECEIVER_IDENTIFIABILITY="+json.dumps({k:v for k,v in r.items() if k not in ("cases","jacobian_rows")},allow_nan=False))
