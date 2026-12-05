from pathlib import Path
import json
import pandas as pd
from solarcooklab.receiver_pathways import audit
from solarcooklab.figures import receiver_pathway_plot, figure_zip

root = Path("results/receiver_pathways")
root.mkdir(parents=True,exist_ok=True)
r = audit()
(root/"report.json").write_text(json.dumps(r,indent=2,allow_nan=False))
for key in ("rows","path_rows","group_rows"):
    pd.DataFrame(r[key]).to_csv(root/(key+".csv"),index=False)
(root/"figures.zip").write_bytes(figure_zip({name:receiver_pathway_plot(r,name) for name in ("potatoes","rice")}))
print("RECEIVER_PATHWAYS="+json.dumps({k:v for k,v in r.items() if k!="cases"},allow_nan=False))
