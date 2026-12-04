"""Prescribed absorber thermal diagnostic with frozen v0.8.1 parameters."""
from dataclasses import asdict,replace
import numpy as np
from .finned_receiver import experiment
from .receiver_assessment import inputs
from .receiver_sensitivity import BASE

SCENARIOS={
    "baseline":{},
    "liquid_k_half":{"liquid_conductivity_ratio":.5},
    "liquid_k_1_5x":{"liquid_conductivity_ratio":1.5},
    "liquid_k_2x":{"liquid_conductivity_ratio":2.},
    "contact_zero":{"absorber_contact_m2K_W":0.},
    "contact_half":{"absorber_contact_m2K_W":BASE[2]/2},
    "contact_double":{"absorber_contact_m2K_W":BASE[2]*2},
}

def diagnostic(names=("potatoes","rice"),scenarios=tuple(SCENARIOS),mesh_mm=5.):
    if not names or not scenarios or "baseline" not in scenarios: raise ValueError("Baseline and experiment required")
    if len(set(names))!=len(names) or len(set(scenarios))!=len(scenarios): raise ValueError("Duplicate scenarios")
    base=inputs(BASE,mesh_mm=mesh_mm)
    cases={};rows=[];forward={}
    for name in names:
        forward[name]=experiment(name,base)
        ref=experiment(name,base,prescribed_absorber=True)
        for scenario in scenarios:
            u=replace(base,**SCENARIOS[scenario])
            c=ref if scenario=="baseline" else experiment(name,u,prescribed_absorber=True)
            cases[name+"__"+scenario]=c
            # Exclude absorber in all comparisons; exact matching observation support.
            fc={(r["field"],r["time_s"]):r for r in forward[name]["matched"] if r["field"]!="absorber_C"}
            bc={(r["field"],r["time_s"]):r for r in ref["matched"]}
            matched=c["matched"]
            paired=[(r,fc[(r["field"],r["time_s"])],bc[(r["field"],r["time_s"])]) for r in matched
                    if (r["field"],r["time_s"]) in fc and (r["field"],r["time_s"]) in bc]
            def rmse(records):
                return float(np.sqrt(np.mean([(r["predicted_C"]-r["measured_C"])**2 for r in records]))) if records else None
            s=c["series"];summary=c["summary"]
            rows.append({"experiment":name,"scenario":scenario,"solid_k_W_mK":.8,"liquid_k_W_mK":.8*u.liquid_conductivity_ratio,
                         "absorber_contact_m2K_W":u.absorber_contact_m2K_W,"duration_s":summary["duration_s"],
                         "termination":summary["termination"],"matched_count":len(matched),
                         "total_count":sum(v["total"] for v in c["metrics"].values()),"paired_count":len(paired),
                         "pcm_rmse_C":rmse(matched),"paired_pcm_rmse_C":rmse([r[0] for r in paired]),
                         "forward_paired_pcm_rmse_C":rmse([r[1] for r in paired]),"boundary_baseline_paired_rmse_C":rmse([r[2] for r in paired]),
                         "lower_rmse_C":c["metrics"]["lower_pcm_C"]["rmse_C"],"upper_rmse_C":c["metrics"]["upper_pcm_C"]["rmse_C"],
                         "upper_final_C":s["upper_pcm_C"][-1],"lower_final_C":s["lower_pcm_C"][-1],
                         "boundary_heat_kJ":s["boundary_heat_J"][-1]/1000,
                         "pcm_stored_kJ":summary["pcm_stored_kJ"],"energy_residual_J":summary["max_abs_energy_residual_J"],
                         "upper_probe_first_sample_at_220_s":summary["upper_probe_first_sample_at_220_s"]})
    return {"validated":False,"source_ci_run":47369081609,"base_parameters":asdict(base),"rows":rows,"cases":cases,"forward":forward,
        "limitations":"Measured absorber imposed by piecewise linear interpolation; no absorber score or optical prediction. Boundary heat is calculated net conduction into PCM/fin/pot domain, not measured calorimetry or absorbed solar energy. Frozen fitted parameters, no new fit. Liquid conductivity varies smoothly over nominal 210–220 C interval; contact scenarios are assumed, not measured. Compare only common observations. Does not establish which mechanism is causal or validate predictive solar performance."}
