"""Synthetic TES benchmark: same aperture/weather schedule, baseline and mesh refinement."""
import json
from dataclasses import asdict
from pathlib import Path
import pandas as pd
from solarcooklab.geometry import BoxDesign,export_design
from solarcooklab.project import run_project
from solarcooklab.storage import preset
from solarcooklab.figures import temperatures,figure_zip

root=Path("results/storage")
root.mkdir(parents=True,exist_ok=True)
d=BoxDesign(glazing_layers=2)
p={"schema_version":1,"name":"Synthetic TES comparison","design":asdict(d),
   "materials":{"insulation":"Mineral wool","absorber":"Black-coated aluminium",
                "glass":"Soda-lime glass","reflector":"Polished aluminium"},
   "thermal_inputs":{"water_kg":0,"initial_C":25,"ambient_C":25,"boiling_C":95},
   "stages":[
       {"name":"Daytime charging","profile":{"time_s":[0,3600,7200,10800,14400],
          "aperture_W":[180,280,300,270,160],"ambient_C":[25,27,29,28,26],"wind_m_s":[1,1,1,1,1]},
          "profile_source":"Synthetic incident aperture power and weather; not measurements"},
       {"name":"Evening discharge","profile":{"time_s":[0,3600,7200,10800],
          "aperture_W":[0,0,0,0],"ambient_C":[23,21,20,19],"wind_m_s":[1,1,1,1]},
          "profile_source":"Synthetic dark evening",
          "thermal_overrides":{"water_kg":1},"initial_temperatures_C":{"pot":25,"water":25}}
   ]}
runs={}
plots={}
for name,cells in (("baseline",None),("tes_4",4),("tes_8",8),("tes_16",16)):
    project=dict(p)
    if cells is not None: project["storage"]=asdict(preset("Dodoma soapstone (CS)",20,cells=cells))
    result=run_project(project)
    runs[name]=[]
    for stage in result["stages"]:
        summary=stage["summary"]
        assert summary["max_abs_energy_residual_J"]<.01
        if summary["storage_diagnostics"] is not None:
            assert summary["storage_diagnostics"]["max_abs_storage_residual_J"]<.1
        runs[name].append(summary)
        df=pd.DataFrame(stage["series"])
        df["absolute_time_s"]=df.time_s+stage["start_s"]
        df.to_csv(root/f"{name}_stage_{stage['stage']}.csv",index=False)
        if name in ("baseline","tes_4"):
            plots[f"{name}_stage_{stage['stage']}"]=temperatures(df,time="absolute_time_s",hours=True)
    (root/f"{name}_project.json").write_text(json.dumps(result["project"],indent=2))
export_design(d,root/"cad",preset("Dodoma soapstone (CS)",20))
(root/"figures.zip").write_bytes(figure_zip(plots))
(root/"summary.json").write_text(json.dumps({"validated":False,"runs":runs},indent=2,allow_nan=False))
for name,stages in runs.items():
    print("TES_BENCHMARK="+json.dumps({"name":name,"stages":stages},allow_nan=False))
