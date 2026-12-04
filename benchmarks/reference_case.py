"""Reproducible synthetic three-hour benchmark, not experimental validation."""
from dataclasses import asdict, replace
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from figentra import apply_style,style_axes,legend_bold,save_figure
from solarcooklab.figures import COLORS,LABELS
apply_style()
from solarcooklab.geometry import BoxDesign
from solarcooklab.materials import MATERIAL_CHOICES
from solarcooklab.thermal import ThermalInputs, solar_profile, simulate

root=Path("results/benchmark")
root.mkdir(parents=True,exist_ok=True)
design=BoxDesign(length=600,width=600,height=250)
materials={k:v[0] for k,v in MATERIAL_CHOICES.items()}
site=dict(latitude=-7.77,longitude=35.69,altitude_m=1600,
          start="2026-12-04T11:00:00+03:00",duration_s=10800,
          rear_azimuth_deg=0.,specular_fraction=.81)
t,q=solar_profile(design,materials,**site,step_s=300,samples=48)
t2,q2=solar_profile(design,materials,**site,step_s=150,samples=96)
inputs=ThermalInputs()
metadata={"design":asdict(design),"materials":materials,"site":site,
          "weather":"Ineichen synthetic clear-sky; no measured weather",
          "validated":False,"thermal_inputs":asdict(inputs),"cases":{}}
fig,axes=plt.subplots(2,2,figsize=(13,9),constrained_layout=True)
for label,u in [("loaded",inputs),("empty",replace(inputs,water_kg=0))]:
    s,r=simulate(design,materials,u,t,q)
    _,fine=simulate(design,materials,u,t2,q2,max_step_s=30,rtol=1e-9)
    frame=pd.DataFrame(s)
    frame.to_csv(root/f"{label}.csv",index=False)
    r["refined_final_temperature_C"]=fine["final_temperature_C"]
    r["final_temperature_delta_C"]={k:fine["final_temperature_C"][k]-v for k,v in r["final_temperature_C"].items()}
    r["refined_duration_s"]=fine["duration_s"]
    r["boiling_status_agrees"]=r["boiling_reached"]==fine["boiling_reached"]
    metadata["cases"][label]=r
    assert r["max_abs_energy_residual_J"] < .01
    assert np.isfinite(frame.to_numpy()).all()
    assert np.all(frame.aperture_W>=0)
    ax=axes[0,0 if label=="loaded" else 1]
    for k in frame:
        if k in COLORS:
            ax.plot(frame.time_s/60,frame[k],label=LABELS[k],color=COLORS[k],lw=2,ls="--" if k=="ambient_C" else "-")
    ax.set(title=f"{label.title()} cooker",xlabel="Time (min)",ylabel="Temperature (°C)")
    style_axes(ax,xlabel="Time [min]",ylabel="Temperature [°C]"); legend_bold(ax,ncol=2)
    if label=="loaded":
        for k,legend in [("absorbed_energy_J","Absorbed"),("signed_external_loss_J","Net external loss"),("stored_energy_J","Stored")]:
            axes[1,1].plot(frame.time_s/60,frame[k]/1000,label=legend)
        axes[1,1].set(title="Loaded cooker energy budget",xlabel="Time (min)",ylabel="Energy (kJ)")
        style_axes(axes[1,1],xlabel="Time [min]",ylabel="Energy [kJ]");legend_bold(axes[1,1])
axes[1,0].plot(t/60,q,label="5 min / 48 rays per axis")
axes[1,0].plot(t2/60,q2,"--",label="2.5 min / 96 rays per axis")
axes[1,0].set(title="Incident aperture power",xlabel="Time (min)",ylabel="Power (W)")
style_axes(axes[1,0],xlabel="Time [min]",ylabel="Power [W]");legend_bold(axes[1,0])
fig.suptitle("SolarCookLab | synthetic clear-sky benchmark (unvalidated)")
save_figure(fig,"benchmark",output_dir=root,close=True)
pd.DataFrame({"time_s":t,"aperture_W":q}).to_csv(root/"solar_profile.csv",index=False)
(root/"summary.json").write_text(json.dumps(metadata,indent=2,allow_nan=False)+"\n")
print("BENCHMARK_SUMMARY="+json.dumps(metadata,allow_nan=False))
for label in ["loaded","empty"]:
    data=pd.read_csv(root/f"{label}.csv")
    for row in data.iloc[np.unique(np.linspace(0,len(data)-1,13,dtype=int))].to_dict("records"):
        print("BENCHMARK_SAMPLE="+json.dumps({"case":label,**row},allow_nan=False))
