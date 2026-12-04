"""Synthetic PCM sensitivity, equal modeled module mass vs sensible reference."""
from dataclasses import asdict,replace
from pathlib import Path
import json
import pandas as pd
from solarcooklab.storage import StorageSpec,preset
from solarcooklab.cover import preset as cover_preset
from solarcooklab.project import run_project
from solarcooklab.geometry import BoxDesign
from solarcooklab.figures import evening_comparison,pcm_phase_plot,figure_zip
root=Path("results/pcm");root.mkdir(parents=True,exist_ok=True)
base=json.loads(Path("results/storage/baseline_project.json").read_text())
d=BoxDesign(**base["design"])
rock=preset("Iringa granite (UG)",20)
mass=rock.mass(d)
density=900
thickness=mass/(density*d.aperture_area_m2)*1000
pcm=StorageSpec("Synthetic PCM module",density,2000,.2,thickness,"Synthetic benchmark, not a commercial product","Assumed fixed-volume effective properties including containment",solidus_C=59,liquidus_C=61,latent_heat_J_kg=150000,liquid_cp_J_kgK=2200,liquid_k_W_mK=.25)
base["cover"]=asdict(cover_preset("Mineral wool",50,bypass_W_K=.1))
base["stages"][1]["cover_on"]=True;base["stages"][1]["initial_temperatures_C"]["cover"]=20
runs={};plots={}
for name,s in (("granite",rock),("pcm_4",pcm),("pcm_8",replace(pcm,cells=8)),("pcm_16",replace(pcm,cells=16))):
    p=dict(base);p["storage"]=asdict(s)
    assert abs(s.mass(d)-mass)<1e-8
    result=run_project(p);runs[name]=result
    for stage in result["stages"]:
        summ=stage["summary"]
        assert summ["max_abs_energy_residual_J"]<.01
        assert summ["storage_diagnostics"]["max_abs_storage_residual_J"]<.1
        df=pd.DataFrame(stage["series"])
        df.to_csv(root/f"{name}_{stage['stage']}.csv",index=False)
        if name=="pcm_4": plots[f"phase_{stage['stage']}"]=pcm_phase_plot(df)
    print("PCM_BENCHMARK="+json.dumps({"name":name,"mass_kg":mass,"thickness_mm":s.thickness_mm,"stages":[x["summary"] for x in result["stages"]]},allow_nan=False))
plots["comparison"]=evening_comparison({"granite":runs["granite"],"pcm_4":runs["pcm_4"]})
(root/"figures.zip").write_bytes(figure_zip(plots))
(root/"summary.json").write_text(json.dumps(runs,indent=2,allow_nan=False))
