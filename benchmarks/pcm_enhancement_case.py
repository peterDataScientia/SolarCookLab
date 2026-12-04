"""PCM effective conductivity/melting/thickness sensitivity, fixed weather."""
from pathlib import Path
import json
import pandas as pd
from solarcooklab.pcm_enhancement import search_pcm
from solarcooklab.figures import pcm_enhancement_plot,figure_zip,evening_comparison
from solarcooklab.project import run_project
root=Path("results/pcm_enhancement");root.mkdir(parents=True,exist_ok=True)
p=json.loads(Path("results/pcm/summary.json").read_text())["pcm_16"]["project"]
depth=p["storage"]["thickness_mm"]
r=search_pcm(p,[1,3,10],[50,60,70],[20,depth],max_storage_mass_kg=15)
assert r["grid_size"]==18 and r["evaluated"]==18 and r["best_screened_id"]
df=pd.DataFrame(r["ranking"]);df.to_csv(root/"ranking.csv",index=False)
(root/"summary.json").write_text(json.dumps(r,indent=2,allow_nan=False))
best=next(x for x in r["ranking"] if x["id"]==r["best_screened_id"])
ref=min(r["references"],key=lambda x:abs(x["mass_kg"]-best["storage_mass_kg"]))
(root/"figures.zip").write_bytes(figure_zip({"sensitivity":pcm_enhancement_plot(df),"comparison":evening_comparison({"PCM scenario":run_project(r["projects"][best["id"]]),"Equal-mass granite":run_project(ref["project"])})}))
print("ENHANCE_BENCHMARK="+json.dumps({"evaluated":r["evaluated"],"best":best,"ranking":r["ranking"]},allow_nan=False))
