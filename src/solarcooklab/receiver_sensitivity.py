"""One-factor mechanism sensitivity, fixed v0.8.1 fitted coefficients.
No ranking as validated model, no refitting, no inferred tracking history.
"""
from dataclasses import replace,asdict
import numpy as np
from .finned_receiver import experiment,FIELDS
from .receiver_assessment import inputs
from .external_reference_data import CHARGE

# Frozen actual selected v0.8.1 benchmark parameters, CI run 47369081609.
BASE=(.26533407669399195,.5014483693800244,.006386856975074225)
SCENARIOS={
    "baseline":{},
    "liquid_2x":{"liquid_vertical_multiplier":2.},
    "liquid_5x":{"liquid_vertical_multiplier":5.},
    "liquid_10x":{"liquid_vertical_multiplier":10.},
    "optical_minus20":{"optical_fraction":BASE[0]*.8},
    "optical_plus20":{"optical_fraction":BASE[0]*1.2},
    "early_weighted":{"optical_time_tilt":-.3},
    "late_weighted":{"optical_time_tilt":.3},
}

def sensitivity(names=("potatoes","rice"),scenarios=tuple(SCENARIOS),mesh_mm=5.):
    if not names or not scenarios or "baseline" not in scenarios: raise ValueError("Baseline and experiment required")
    if len(set(names))!=len(names) or len(set(scenarios))!=len(scenarios): raise ValueError("Duplicate scenarios")
    base=inputs(BASE,mesh_mm=mesh_mm);cases={};rows=[]
    for name in names:
        ref=experiment(name,base)
        for scenario in scenarios:
            u=replace(base,**SCENARIOS[scenario])
            c=ref if scenario=="baseline" else experiment(name,u)
            key=name+"__"+scenario;cases[key]=c
            a=np.asarray(CHARGE[name]);matched=[r for r in c["matched"]];refmap={(r["field"],r["time_s"]):r for r in ref["matched"]}
            paired=[(r,refmap[(r["field"],r["time_s"])]) for r in matched if (r["field"],r["time_s"]) in refmap]
            err=lambda rec:rec["predicted_C"]-rec["measured_C"]
            rmse=lambda e:float(np.sqrt(np.mean(np.square(e)))) if len(e) else None
            end=min(c["summary"]["duration_s"],ref["summary"]["duration_s"])
            at=lambda v,k:float(np.interp(end,v["series"]["time_s"],v["series"][k]))
            row={"experiment":name,"scenario":scenario,**{k:asdict(u)[k] for k in ("optical_fraction","optical_time_tilt","liquid_vertical_multiplier")},
                 "duration_s":c["summary"]["duration_s"],"termination":c["summary"]["termination"],
                 "coverage_fraction":len(matched)/(3*(len(a)-1)),"matched_count":len(matched),"paired_count":len(paired),
                 "common_duration_s":end,"rmse_C":rmse([err(r) for r in matched]),
                 "paired_rmse_C":rmse([err(r) for r,_ in paired]),"baseline_paired_rmse_C":rmse([err(r) for _,r in paired]),
                 "absorbed_common_kJ":at(c,"absorbed_J")/1000,
                 "baseline_absorbed_common_kJ":at(ref,"absorbed_J")/1000,
                 "stored_common_kJ":at(c,"pcm_enthalpy_gain_J")/1000,
                 "baseline_stored_common_kJ":at(ref,"pcm_enthalpy_gain_J")/1000,
                 "upper_pcm_common_C":at(c,"upper_pcm_C"),
                 "baseline_upper_pcm_common_C":at(ref,"upper_pcm_C"),
                 "final_melt_progress_proxy":c["summary"]["final_melt_progress_proxy"],
                 "upper_probe_first_sample_at_220_s":c["summary"]["upper_probe_first_sample_at_220_s"],
                 "peak_extra_upward_heat_transfer_W":c["summary"]["peak_extra_upward_heat_transfer_W"],
                 "energy_residual_J":c["summary"]["max_abs_energy_residual_J"]}
            row.update({field+"_rmse_C":c["metrics"][field]["rmse_C"] for field in FIELDS})
            rows.append(row)
    return {"validated":False,"base_parameters":asdict(base),"source_ci_run":47369081609,"rows":rows,"cases":cases,
            "limitations":"One-factor sensitivity around frozen potato-fitted parameters, not refitting or independent validation. Effective vertical PCM flux is a bounded melt-gated proxy for buoyant mixing, not a Nusselt/Rayleigh correlation or CFD. Optical ramps are hypothetical equal-absorbed-energy schedules over the full profile, not observed tracking. Compare only paired observations/common duration; early termination is not improvement. Melt progress is nominal temperature-based proxy, not measured liquid mass fraction."}
