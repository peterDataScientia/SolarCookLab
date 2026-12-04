from pathlib import Path
import json
import pandas as pd
from solarcooklab.receiver_diagnostic import diagnostic
from solarcooklab.figures import receiver_diagnostic_plot,figure_zip
root=Path("results/receiver_diagnostic");root.mkdir(parents=True,exist_ok=True)
r=diagnostic()
(root/"report.json").write_text(json.dumps(r,indent=2,allow_nan=False))
pd.DataFrame(r["rows"]).to_csv(root/"diagnostic.csv",index=False)
for name,c in r["cases"].items():
    pd.DataFrame(c["series"]).to_csv(root/f"{name}.csv",index=False)
    pd.DataFrame(c["matched"]).to_csv(root/f"{name}_matched.csv",index=False)
(root/"figures.zip").write_bytes(figure_zip({name+"_"+field:receiver_diagnostic_plot(r,name,field) for name in ("potatoes","rice") for field in ("lower_pcm_C","upper_pcm_C")}))
print("RECEIVER_DIAGNOSTIC="+json.dumps({k:v for k,v in r.items() if k not in ("cases","forward")},allow_nan=False))
