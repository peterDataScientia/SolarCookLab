"""Frozen-parameter discharge sensitivity and residual/phase diagnostics.

No optimizer, no adjustment of salt properties, no independent validation.
"""
from dataclasses import replace
from math import sqrt
import numpy as np
from .receiver_discharge import evaluate
from .receiver_assessment import inputs
from .receiver_sensitivity import BASE
from .finned_receiver import experiment
from .external_reference_data import COOK,SALT_SOURCE

SCENARIOS={
    "nominal":{},
    "conductance_low":{"conductance_W_K":1.5},
    "conductance_high":{"conductance_W_K":4.5},
    "load_loss_low":{"load_loss_W_K":.25},
    "load_loss_high":{"load_loss_W_K":.75},
    "receiver_loss_low":{"receiver_loss_scale":.5},
    "receiver_loss_high":{"receiver_loss_scale":1.5},
    "ambient_low":{"ambient_C":25.},
    "ambient_high":{"ambient_C":35.},
}
MODES=("probe_initialized","charge_restart")
FIELDS=("lower","upper","load")
FINE=("nominal","conductance_low")
PHASES=("above_interval","within_interval","below_interval")


def phase(t):
    return "above_interval" if t>=220 else "below_interval" if t<=210 else "within_interval"


def records(case):
    """Compare exact observations only; keep separate initialization diagnostics."""
    out=[];initial={}
    for m in case["matched"]:
        for field in FIELDS:
            measured=m[field+"_measured_C"];predicted=m[field+"_predicted_C"]
            if m["initial_observation"]:initial[field]=predicted-measured
            # Rice load restarts at measured 30.4 C, not a prediction.
            if field=="load" and m["load_initial_condition"]:initial[field]=predicted-measured
            eligible=m["protocol_comparable"] and not m["initial_observation"] and not (field=="load" and m["load_initial_condition"])
            err=predicted-measured
            out.append(dict(time_min=m["time_min"],batch=m["batch"],field=field,
                measured_C=measured,predicted_C=predicted,residual_C=err,
                difference_from_initial_residual_C=err-initial[field],
                measured_phase=phase(measured) if field!="load" else None,
                predicted_phase=phase(predicted) if field!="load" else None,
                comparable=bool(eligible)))
    return out


def stats(rows):
    e=[r["residual_C"] for r in rows]
    d=[r["difference_from_initial_residual_C"] for r in rows]
    return dict(n=len(e),rmse_C=sqrt(sum(x*x for x in e)/len(e)) if e else None,
        bias_C=sum(e)/len(e) if e else None,
        change_rmse_C=sqrt(sum(x*x for x in d)/len(d)) if d else None)


def paired(a,b,field):
    """Compare only identical observation keys; report coverage before ranking."""
    aa={r["time_min"]:r for r in a if r["field"]==field and r["comparable"]}
    bb={r["time_min"]:r for r in b if r["field"]==field and r["comparable"]}
    common=sorted(aa.keys()&bb.keys())
    x=stats([aa[k] for k in common]);y=stats([bb[k] for k in common])
    return dict(n_common=len(common),n_reference=len(aa),n_candidate=len(bb),
        same_coverage=bool(common and len(common)==len(aa)==len(bb)),
        rmse_reference_C=x["rmse_C"],rmse_candidate_C=y["rmse_C"],
        delta_rmse_C=y["rmse_C"]-x["rmse_C"] if common else None,
        prediction_difference_rmse_C=sqrt(sum((bb[k]["predicted_C"]-aa[k]["predicted_C"])**2 for k in common)/len(common)) if common else None)


def compare_cases(reference,candidate,field):
    return {**paired(records(reference),records(candidate),field),
        "full_schedule_pair":reference["summary"]["termination"]==candidate["summary"]["termination"]=="schedule_end"
        and reference["summary"]["duration_s"]==candidate["summary"]["duration_s"]}


def audit(names=("potatoes","rice"),*,meshes=(5.,2.5),scenarios=None,charge_cache=None):
    if not names or len(set(names))!=len(names) or not set(names)<=set(COOK):raise ValueError("Invalid experiment selection")
    if not meshes or len(set(meshes))!=len(meshes) or not set(meshes)<={5.,2.5}:raise ValueError("Invalid mesh selection")
    requested=tuple(SCENARIOS) if scenarios is None else tuple(scenarios)
    if not requested or "nominal" not in requested or len(set(requested))!=len(requested) or not set(requested)<=set(SCENARIOS):raise ValueError("Select unique scenarios including nominal")
    cases={};residual_rows=[];summary=[];phase_rows=[];sensitivity=[];initialization=[];mesh_rows=[]
    for name in names:
        for mm in meshes:
            u=replace(inputs(BASE),mesh_mm=mm,max_step_s=15.)
            charge=charge_cache.get((name,mm)) if charge_cache else None
            if charge is None:charge=experiment(name,u)
            chosen=requested if mm==5 or len(meshes)==1 else tuple(s for s in requested if s in FINE)
            for mode in MODES:
                for scenario in chosen:
                    c=evaluate(name,u,mode,charge=charge,discharge_options=SCENARIOS[scenario])
                    if c["summary"]["max_abs_energy_residual_J"]>.05:raise RuntimeError("Discharge energy ledger failed closure")
                    c["scenario"]=scenario
                    key="__".join((name,str(mm),mode,scenario));rr=records(c);cases[key]=c
                    meta=dict(experiment=name,mesh_mm=mm,mode=mode,scenario=scenario)
                    residual_rows.extend({**meta,**r} for r in rr)
                    for field in FIELDS:
                        valid=[r for r in rr if r["field"]==field and r["comparable"]]
                        start=next(r for r in rr if r["field"]==field and r["time_min"]==0)
                        row={**meta,"field":field,"initial_error_C":start["residual_C"],**stats(valid),
                            "termination":c["summary"]["termination"],"duration_s":c["summary"]["duration_s"],
                            "initial_receiver_energy_J":c["initial_receiver_energy_J"],
                            "heat_to_load_kJ":c["summary"]["heat_to_load_J"]/1000,
                            "receiver_loss_kJ":c["summary"]["receiver_loss_J"]/1000,
                            "load_loss_kJ":c["summary"]["load_loss_J"]/1000,
                            "final_solidification_proxy":c["summary"]["solidification_proxy"]}
                        if field!="load":
                            row.update(predicted_below_interval_count=sum(r["predicted_phase"]=="below_interval" for r in valid),
                                measured_below_interval_count=sum(r["measured_phase"]=="below_interval" for r in valid),
                                phase_disagreement_count=sum(r["measured_phase"]!=r["predicted_phase"] for r in valid))
                            for ph in PHASES:
                                phase_rows.append({**meta,"field":field,"observed_phase":ph,**stats([r for r in valid if r["measured_phase"]==ph])})
                        summary.append(row)
    def get(name,mm,mode,scenario):
        return cases.get("__".join((name,str(mm),mode,scenario)))
    for name in names:
        for mm in meshes:
            for mode in MODES:
                ref=get(name,mm,mode,"nominal")
                for scenario in requested:
                    c=get(name,mm,mode,scenario)
                    if scenario=="nominal" or c is None:continue
                    for field in FIELDS:
                        sensitivity.append(dict(experiment=name,mesh_mm=mm,mode=mode,scenario=scenario,field=field,
                            **compare_cases(ref,c,field)))
            for scenario in requested:
                probe=get(name,mm,MODES[0],scenario);forward=get(name,mm,MODES[1],scenario)
                if probe is None or forward is None:continue
                for field in FIELDS:
                    initialization.append(dict(experiment=name,mesh_mm=mm,scenario=scenario,field=field,
                        **compare_cases(probe,forward,field),
                        initial_receiver_energy_difference_kJ=(forward["initial_receiver_energy_J"]-probe["initial_receiver_energy_J"])/1000))
        if set(meshes)=={5.,2.5}:
            for mode in MODES:
                for scenario in FINE:
                    a=get(name,5.,mode,scenario);b=get(name,2.5,mode,scenario)
                    if a is None or b is None:continue
                    for field in FIELDS:
                        mesh_rows.append(dict(experiment=name,mode=mode,scenario=scenario,field=field,**compare_cases(a,b,field)))
    return dict(source=SALT_SOURCE,cases=cases,summary_rows=summary,residual_rows=residual_rows,phase_rows=phase_rows,
        sensitivity_rows=sensitivity,initialization_rows=initialization,mesh_rows=mesh_rows,validated=False,parameters_fitted=False,
        limitations="Baseline geometry and frozen charging parameters only. One-factor discharge perturbations are illustrative, not measured ranges or fitted coefficients. Receiver-loss scale multiplies bottom, side and top effective loss coefficients; ambient sweep holds incoming food temperatures fixed. No changed PCM properties or momentum equations. Probe initialization is conditional on observed probes and assumed metal/profile; charge restart uses complete simulated charge field. Initial-error-subtracted change RMSE is descriptive, not causal error decomposition. Phase categories refer to nominal 210–220 °C temperature interval, not measured phase fraction. Exact matched observations only; potatoes after 11 min excluded, and initial load values excluded at 0 and rice replacement at 20 min. No independent validation or food doneness.")
