"""Conditional local internal parameter sensitivity; no new fit."""
from dataclasses import asdict,replace
import numpy as np
from .finned_receiver import experiment
from .receiver_assessment import inputs
from .receiver_sensitivity import BASE

NAMES=("absorber_contact_m2K_W","fin_contact_m2K_W","liquid_conductivity_ratio","probe_x_mm")
LOW=np.array([0.,0.,.5,4.])
HIGH=np.array([.015,.005,2.,16.])
CENTER=np.array([BASE[2],0.,1.,10.])
SCENARIOS={"baseline":{},"fin_R_0_001":{"fin_contact_m2K_W":.001},
    "fin_R_0_003":{"fin_contact_m2K_W":.003},"fin_R_0_005":{"fin_contact_m2K_W":.005},
    "probe_x_4":{"probe_x_mm":4.},"probe_x_16":{"probe_x_mm":16.}}

def _summary(J,names=NAMES):
    J=np.asarray(J,float)
    if J.ndim!=2 or J.shape[1]!=len(names) or not np.isfinite(J).all(): raise ValueError("Invalid sensitivity matrix")
    _,sing,Vt=np.linalg.svd(J,full_matrices=False)
    norms=np.linalg.norm(J,axis=0)
    normed=np.divide(J,norms,out=np.zeros_like(J),where=norms>1e-12)
    cos=normed.T@normed
    rank=int(np.sum(sing>sing[0]*.01)) if sing[0]>1e-12 else 0
    condition=float(sing[0]/sing[-1]) if len(sing)==len(names) and sing[-1]>1e-12 else None
    return {"singular_values_C":sing.tolist(),"relative_singular_values":(sing/sing[0]).tolist() if sing[0]>1e-12 else [0.]*len(sing),
        "effective_rank_at_1pct":rank,"condition_number":condition,
        "column_rms_C_per_range":dict(zip(names,np.sqrt(np.mean(J**2,axis=0)).tolist())),
        "column_cosines":[[float(cos[a,b]) if norms[a]>1e-12 and norms[b]>1e-12 else None for b in range(len(names))] for a in range(len(names))],
        "weakest_resolved_direction":dict(zip(names,Vt[-1].tolist())) if len(sing)==len(names) else None,
        "parameter_count":len(names),"observation_count":int(J.shape[0])}

def _jacobian(evaluate,center,low,high,step):
    span=high-low
    x=np.asarray(center,float)
    y=evaluate(x)
    columns=[];schemes=[]
    for j in range(len(x)):
        h=step*span[j];delta=np.zeros_like(x);delta[j]=h
        if x[j]-h>=low[j] and x[j]+h<=high[j]:
            col=(evaluate(x+delta)-evaluate(x-delta))/(2*step)
            scheme="central"
        elif x[j]+2*h<=high[j]:
            col=(-3*y+4*evaluate(x+delta)-evaluate(x+2*delta))/(2*step)
            scheme="forward_2nd_order"
        elif x[j]-2*h>=low[j]:
            col=(3*y-4*evaluate(x-delta)+evaluate(x-2*delta))/(2*step)
            scheme="backward_2nd_order"
        else: raise ValueError("Sensitivity step exceeds parameter bounds")
        columns.append(col);schemes.append(scheme)
    return np.column_stack(columns),schemes

def _compare(coarse,fine):
    report=_summary(fine)
    report["coarse_singular_values_C"]=_summary(coarse)["singular_values_C"]
    report["relative_column_step_disagreement"]={n:float(np.linalg.norm(coarse[:,j]-fine[:,j])/max(np.linalg.norm(fine[:,j]),1e-12)) for j,n in enumerate(NAMES)}
    return report

def characterize(names=("potatoes","rice"),mesh_mm=5.,steps=(.05,.025),include_scenarios=True):
    if not names or len(set(names))!=len(names): raise ValueError("Unique experiment names required")
    if len(steps)!=2 or not 0<steps[1]<steps[0]<=.1: raise ValueError("Two decreasing fractional perturbations required")
    if not 2<=mesh_mm<=5.: raise ValueError("Characterization needs mesh <=5 mm to support probe sensitivity")
    base=inputs(BASE,mesh_mm=mesh_mm);rows=[];cases={};matrices={};observation_rows=[];summaries={}
    for name in names:
        cache={}
        def case(x):
            key=tuple(map(float,x))
            if key not in cache:
                u=replace(base,**dict(zip(NAMES,key)))
                c=experiment(name,u,prescribed_absorber=True)
                if c["summary"]["termination"]!="schedule_end" or len(c["matched"])!=22:
                    raise RuntimeError("Incomplete conditional trajectory; no Jacobian extrapolation")
                if abs(c["summary"]["probe_x_m"]-u.probe_x_mm/1000)>1e-9:
                    raise RuntimeError("Probe interpolation clamped; refine mesh")
                cache[key]=c
            return cache[key]
        def evaluate(x):
            return np.array([r["predicted_C"] for r in case(x)["matched"]])
        ref=case(CENTER)
        coarse,schemes=_jacobian(evaluate,CENTER,LOW,HIGH,steps[0])
        fine,_=_jacobian(evaluate,CENTER,LOW,HIGH,steps[1])
        matrices[name]=(coarse,fine)
        report=_compare(coarse,fine)
        report["difference_schemes"]=dict(zip(NAMES,schemes))
        summaries[name]=report
        for r,a,b in zip(ref["matched"],coarse,fine):
            observation_rows.append({"experiment":name,"field":r["field"],"time_s":r["time_s"],"measured_C":r["measured_C"],"baseline_C":r["predicted_C"],
                **{"coarse_"+n:float(v) for n,v in zip(NAMES,a)},**{"fine_"+n:float(v) for n,v in zip(NAMES,b)}})
        for scenario,changes in (SCENARIOS if include_scenarios else {"baseline":{}}).items():
            x=CENTER.copy()
            for k,v in changes.items(): x[NAMES.index(k)]=v
            c=case(x);cases[name+"__"+scenario]=c
            errors=[r["predicted_C"]-r["measured_C"] for r in c["matched"]]
            rows.append({"experiment":name,"scenario":scenario,**dict(zip(NAMES,map(float,x))),
                "pcm_rmse_C":float(np.sqrt(np.mean(np.square(errors)))),
                "lower_rmse_C":c["metrics"]["lower_pcm_C"]["rmse_C"],"upper_rmse_C":c["metrics"]["upper_pcm_C"]["rmse_C"],
                "lower_final_C":c["series"]["lower_pcm_C"][-1],"upper_final_C":c["series"]["upper_pcm_C"][-1],
                "pcm_stored_kJ":c["summary"]["pcm_stored_kJ"],"energy_residual_J":c["summary"]["max_abs_energy_residual_J"],
                "matched_count":len(c["matched"]),"probe_actual_x_mm":1000*c["summary"]["probe_x_m"]})
        report["forward_evaluations"]=len(cache)
    joint=_compare(np.vstack([matrices[n][0] for n in names]),np.vstack([matrices[n][1] for n in names]))
    joint["difference_schemes"]=summaries[names[0]]["difference_schemes"]
    return {"validated":False,"parameters_fitted":False,"source_ci_run":47369081609,"base_parameters":asdict(base),
        "parameter_order":list(NAMES),"scales":{n:[float(a),float(b)] for n,a,b in zip(NAMES,LOW,HIGH)},
        "center":dict(zip(NAMES,CENTER.tolist())),"fractional_steps":list(steps),"per_experiment":summaries,"joint":joint,
        "rows":rows,"jacobian_rows":observation_rows,"cases":cases,
        "limitations":"Conditional local sensitivity of PCM probes with measured absorber boundary; no optical parameters fitted or scored. Fin-only resistance excludes absorber and cooking-base PCM interfaces. Common lateral probe x in central gap is assumed; heights held fixed, y unresolved. Derivatives scaled to analyst-selected ranges; zero fin resistance uses one-sided derivative. SVD, 1% effective rank and sensitivity cosines are local diagnostics, not confidence intervals or proof of identifiability. Compare both finite difference scales. Both experiments previously inspected; not independent validation."}
