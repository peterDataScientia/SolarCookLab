"""Bounded integrated design grid under the reference fixed aperture profile."""
import json
from pathlib import Path
import pandas as pd
from solarcooklab.storage import preset as sp
from solarcooklab.cover import preset as cp
from solarcooklab.design_opt import optimize_project
from solarcooklab.figures import pareto_plot,figure_zip
from solarcooklab.geometry import BoxDesign,export_design
from solarcooklab.storage import StorageSpec
from solarcooklab.cover import CoverSpec
root=Path("results/integrated");root.mkdir(parents=True,exist_ok=True)
base=json.loads(Path("results/storage/baseline_project.json").read_text())
ss=[None]+[sp(label,t) for label in ("Dodoma soapstone (CS)","Iringa granite (UG)") for t in (10,20,40)]
cc=[None]+[cp(label,t,bypass_W_K=.1) for label in ("Mineral wool","Cork") for t in (25,50)]
r=optimize_project(base,ss,cc,[50,100],max_mass_kg=45)
assert r["grid_size"]==70 and r["evaluated"]>0 and r["pareto_ids"]
df=pd.DataFrame(r["ranking"]);df.to_csv(root/"ranking.csv",index=False)
(root/"summary.json").write_text(json.dumps(r,indent=2,allow_nan=False))
(root/"figures.zip").write_bytes(figure_zip({"mass_temperature":pareto_plot(df)}))
best=r["projects"][r["best_thermal_id"]]
(root/"best_project.json").write_text(json.dumps(best,indent=2))
export_design(BoxDesign(**best["design"]),root/"cad",StorageSpec(**best["storage"]) if best.get("storage") else None,CoverSpec(**best["cover"]) if best.get("cover") else None)
print("JOINT_BENCHMARK="+json.dumps({"grid_size":r["grid_size"],"evaluated":r["evaluated"],"excluded":len(r["excluded"]),"best":r["ranking"][0],"pareto":[x for x in r["ranking"] if x["pareto"]]},allow_nan=False))
