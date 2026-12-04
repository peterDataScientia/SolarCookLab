"""Repeatable optimization case from the exported user scenario; synthetic weather."""
from dataclasses import asdict, replace
from pathlib import Path
import json
import pandas as pd
from solarcooklab.geometry import BoxDesign
from solarcooklab.materials import MATERIAL_CHOICES
from solarcooklab.thermal import ThermalInputs
from solarcooklab.convection import standard_pressure_pa
from solarcooklab.optimization import solar_schedule,optimize_reflector,compare_glazing
d=BoxDesign(reflector_angle=36,glazing_layers=2,glazing_gap_mm=12)
m={k:v[0] for k,v in MATERIAL_CHOICES.items()}
u=ThermalInputs(absorber_delivery_fraction=.55,air_pressure_pa=standard_pressure_pa(1600))
site=dict(latitude=-7.77,longitude=35.69,altitude_m=1600,start="2026-12-04T12:00:00+03:00",duration_s=10800)
t,s=solar_schedule(**site)
o=optimize_reflector(d,m,t,s,0,.81)
b=o["best"]
g=compare_glazing(replace(d,reflector_angle=b["angle_deg"]),m,u,t,s,b["rear_azimuth_deg"],.81)
legacy=compare_glazing(replace(d,reflector_angle=b["angle_deg"]),m,replace(u,gap_model="constant"),t,s,b["rear_azimuth_deg"],.81)
root=Path("results/optimization"); root.mkdir(parents=True,exist_ok=True)
meta={"design":asdict(d),"materials":m,"thermal_inputs":asdict(u),"site":site,"optical":o,"glazing":g,"legacy_glazing":legacy,"validated":False}
(root/"summary.json").write_text(json.dumps(meta,indent=2,allow_nan=False))
pd.DataFrame(o["ranking"]).to_csv(root/"reflector_ranking.csv",index=False)
pd.DataFrame(g["ranking"]).to_csv(root/"glazing_ranking.csv",index=False)
pd.DataFrame(legacy["ranking"]).to_csv(root/"legacy_glazing_ranking.csv",index=False)
print("OPTIMIZATION_SUMMARY="+json.dumps({"baseline":o["baseline"],"best":b,"improvement_percent":o["improvement_percent"],"coarse_candidates":o["coarse_candidates"],"refined_candidates":o["refined_candidates"],"glazing":g,"legacy_glazing":legacy},allow_nan=False))
