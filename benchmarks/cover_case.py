"""Factorial synthetic night-cover comparison, using the existing TES reference schedule."""
from copy import deepcopy
from dataclasses import asdict
from pathlib import Path
import json
import pandas as pd
from solarcooklab.project import run_project
from solarcooklab.storage import preset as storage_preset
from solarcooklab.cover import preset
from solarcooklab.geometry import BoxDesign,export_design
from solarcooklab.figures import evening_comparison,figure_zip
root=Path("results/night_cover");root.mkdir(parents=True,exist_ok=True)
base=json.loads(Path("results/storage/baseline_project.json").read_text())
d=BoxDesign(**base["design"])
spec=preset("Mineral wool",50)
storage=storage_preset("Dodoma soapstone (CS)",20)
results={}
for name,tes,covered in (("baseline",False,False),("storage_only",True,False),("cover_only",False,True),("storage_and_cover",True,True)):
    p=deepcopy(base)
    if tes: p["storage"]=asdict(storage)
    if covered:
        p["cover"]=asdict(spec);p["stages"][1]["cover_on"]=True
        p["stages"][1]["initial_temperatures_C"]["cover"]=20
    result=run_project(p);results[name]=result
    for stage in result["stages"]:
        s=stage["summary"]
        assert s["max_abs_energy_residual_J"]<.01
        if s["cover_diagnostics"]: assert s["cover_diagnostics"]["max_abs_cover_residual_J"]<.01
        pd.DataFrame(stage["series"]).to_csv(root/f"{name}_{stage['stage']}.csv",index=False)
    (root/f"{name}_project.json").write_text(json.dumps(result["project"],indent=2))
    print("COVER_BENCHMARK="+json.dumps({"name":name,"stages":[x["summary"] for x in result["stages"]]},allow_nan=False))
(root/"summary.json").write_text(json.dumps({k:[s["summary"] for s in v["stages"]] for k,v in results.items()},indent=2,allow_nan=False))
(root/"figures.zip").write_bytes(figure_zip({"evening_comparison":evening_comparison(results)}))
export_design(d,root/"cad",storage,spec)
