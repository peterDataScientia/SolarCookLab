from pathlib import Path
import json
import pandas as pd
from solarcooklab.model_assessment import assess
from solarcooklab.figures import reconstruction_plot,figure_zip
root=Path("results/model_assessment");root.mkdir(parents=True,exist_ok=True)
r=assess();plots={}
(root/"report.json").write_text(json.dumps(r,indent=2,allow_nan=False))
for key in ("loaded_fit","unloaded_fit","retrospective_test"):
    c=r[key];pd.DataFrame(c["series"]).to_csv(root/f"{key}_prediction.csv",index=False)
    pd.DataFrame(c["report"]["rows"]).to_csv(root/f"{key}_matched.csv",index=False)
    plots[key]=reconstruction_plot(c)
(root/"figures.zip").write_bytes(figure_zip(plots))
print("MULTICONDITION_BENCHMARK="+json.dumps({k:v for k,v in r.items() if k not in plots and k!="assumptions"}|{"cases":{k:{"report":r[k]["report"],"summary":r[k]["summary"]} for k in plots}},allow_nan=False))
