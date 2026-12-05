"""Shortlisted receiver design verification under prescribed and forward solar forcing."""
from dataclasses import asdict, replace
from itertools import product
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from .finned_receiver import experiment
from .receiver_assessment import inputs
from .receiver_sensitivity import BASE
from .receiver_geometry import CONTACTS
from .receiver_design import DESIGNS, _objectives, pareto
from .receiver_resolution import _check
from .external_reference_data import CHARGE
from scipy.integrate import trapezoid

SHORTLIST={"baseline":"baseline","A":"spacing_24","B":"t2_s24_g1","C":"t4_s24_g1"}
MODES=("prescribed_absorber","solar_forward")
MESHES=(5.,2.5)


def _evaluate(task):
    label,name,contact,mode,mm=task
    base=inputs(BASE);af,fr=CONTACTS[contact]
    u=replace(base,mesh_mm=mm,max_step_s=15.,absorber_contact_m2K_W=base.absorber_contact_m2K_W*af,
              fin_contact_m2K_W=fr,**DESIGNS[SHORTLIST[label]])
    c=experiment(name,u,prescribed_absorber=mode=="prescribed_absorber")
    # All candidates must complete the same 110 min boundary schedule and use the
    # same probe coordinate; never rank truncated/stopped cases as full runs.
    _check(c)
    s=c["series"]
    m=_objectives(c,u)
    if mode=="solar_forward":
        if c["metrics"]["absorber_C"]["matched"]!=len(c["observations"])-1:
            raise RuntimeError("Incomplete absorber observation support")
        incident_ledger=s["incident_J"][-1]/1000
        data=np.asarray(CHARGE[name],float)
        # Exact integral of the same piecewise-linear forcing, independent of
        # adaptive solver quadrature; avoid comparing tiny ledger errors as input changes.
        incident=float(1.13*trapezoid(data[:,-1],x=data[:,0]*60)/1000)
        absorbed=s["absorbed_J"][-1]/1000
        if not np.isclose(incident_ledger,incident,rtol=1e-4,atol=1e-6):
            raise RuntimeError("Incident solar ledger disagrees with integrated forcing")
        m.update(incident_solar_kJ=incident,incident_ledger_kJ=incident_ledger,incident_ledger_error_J=(incident_ledger-incident)*1000,
                 modeled_pcm_gain_per_incident=m["stored_kJ"]/incident if incident>0 else None,
                 bottom_loss_kJ=s["bottom_loss_J"][-1]/1000,
                 absorber_rmse_C=c["metrics"]["absorber_C"]["rmse_C"])
    else:
        m.update(incident_solar_kJ=None,incident_ledger_kJ=None,incident_ledger_error_J=None,modeled_pcm_gain_per_incident=None,bottom_loss_kJ=None,absorber_rmse_C=None)
    m.update(side_loss_kJ=s["side_loss_J"][-1]/1000,top_loss_kJ=s["top_loss_J"][-1]/1000)
    row={"design":label,"geometry":SHORTLIST[label],"experiment":name,"contact":contact,"mode":mode,"mesh_mm":mm,
         "duration_s":c["summary"]["duration_s"],"termination":c["summary"]["termination"],"probe_x_mm":c["summary"]["probe_x_m"]*1000,
         "lower_rmse_original_reference_C":c["metrics"]["lower_pcm_C"]["rmse_C"],
         "upper_rmse_original_reference_C":c["metrics"]["upper_pcm_C"]["rmse_C"],
         "final_absorber_C":s["absorber_C"][-1],"final_lower_C":s["lower_pcm_C"][-1],"final_upper_C":s["upper_pcm_C"][-1],
         "peak_temperature_C":c["summary"]["peak_temperature_C"],**m}
    return task,row,c


def audit(names=("potatoes","rice"),designs=tuple(SHORTLIST),contacts=tuple(CONTACTS),*,workers=1):
    for values,allowed in ((names,("potatoes","rice")),(designs,SHORTLIST),(contacts,CONTACTS)):
        if not values or len(set(values))!=len(values) or any(x not in allowed for x in values):
            raise ValueError("Choose unique known scenarios")
    if "baseline" not in designs:raise ValueError("Baseline required")
    if type(workers) is not int or not 1<=workers<=8:raise ValueError("Workers 1–8")
    tasks=list(product(designs,names,contacts,MODES,MESHES))
    if workers==1:
        evaluated=map(_evaluate,tasks)
        results=list(evaluated)
    else:
        with ProcessPoolExecutor(max_workers=workers) as executor:
            results=list(executor.map(_evaluate,tasks))
    rows=[];cases={};lookup={}
    for key,row,c in results:
        lookup[key]=(row,c);rows.append(row)
        cases["__".join(map(str,key))]=c
    paired=[]
    for label,name,contact,mode in product(designs,names,contacts,MODES):
        a,ac=lookup[label,name,contact,mode,5.]
        b,bc=lookup[label,name,contact,mode,2.5]
        _check(bc,ac)
        if a["duration_s"]!=b["duration_s"]: raise RuntimeError("Unequal comparison duration")
        row={"design":label,"experiment":name,"contact":contact,"mode":mode}
        for k in ("stored_kJ","uniformity_sd_C","melt_proxy"):
            row[k+"_coarse"]=a[k];row[k+"_fine"]=b[k];row[k+"_fine_minus_coarse"]=b[k]-a[k]
        for field in ("absorber_C","lower_pcm_C","upper_pcm_C"):
            # Same support, sampled every 60 s and at observation knots.
            t=np.asarray(bc["series"]["time_s"]);delta=np.asarray(bc["series"][field])-np.interp(t,ac["series"]["time_s"],ac["series"][field])
            row[field+"_mesh_rmse_C"]=float(np.sqrt(np.mean(delta**2)))
        paired.append(row)
    # Within-mode, same-mesh, same forcing/contact comparisons only.
    for r in rows:
        ref=lookup["baseline",r["experiment"],r["contact"],r["mode"],r["mesh_mm"]][0]
        if r["duration_s"]!=ref["duration_s"]:raise RuntimeError("Unequal baseline horizon")
        if r["mode"]=="solar_forward" and r["incident_solar_kJ"]!=ref["incident_solar_kJ"]:
            raise RuntimeError("Unequal solar forcing")
        for k in ("stored_kJ","uniformity_sd_C","melt_proxy","fin_mass_kg"):
            r[k+"_delta_baseline"]=r[k]-ref[k]
    summary=[]
    for mode,mm in product(MODES,MESHES):
        group=[]
        for label in designs:
            rr=[r for r in rows if r["design"]==label and r["mode"]==mode and r["mesh_mm"]==mm]
            group.append({"design":label,"mode":mode,"mesh_mm":mm,"worst_stored_kJ":min(r["stored_kJ"] for r in rr),
                          "worst_uniformity_sd_C":max(r["uniformity_sd_C"] for r in rr),"worst_melt_proxy":min(r["melt_proxy"] for r in rr),
                          "fin_mass_kg":rr[0]["fin_mass_kg"],
                          "min_paired_storage_delta_kJ":min(r["stored_kJ_delta_baseline"] for r in rr),
                          "max_paired_storage_delta_kJ":max(r["stored_kJ_delta_baseline"] for r in rr),
                          "all_scenarios_storage_improved":all(r["stored_kJ_delta_baseline"]>0 for r in rr),
                          "max_peak_temperature_C":max(r["peak_temperature_C"] for r in rr)})
        for r,flag in zip(group,pareto(group)):r["shortlist_pareto"]=flag
        summary.extend(group)
    return {"validated":False,"parameters_fitted":False,"source_ci_run":47496947989,"base_parameters":asdict(inputs(BASE)),
            "shortlist":{d:SHORTLIST[d] for d in designs},"summary_rows":summary,"scenario_rows":rows,"mesh_rows":paired,"cases":cases,
            "limitations":"Same 110 min data-derived forcing, frozen v0.8.1 optical/loss/contact parameter assumptions and fixed PCM mass; derived dish beam irradiance from reference workbook, not direct DNI. Forward mode predicts absorber after the measured initial condition; prescribed mode imposes measured absorber throughout. No calibration or new experimental data. Design comparisons are within identical forcing/contact/mode, not independent validation. Fine mesh 2.5 mm vs 5 mm verifies sensitivity only, not continuum convergence. Pareto status is limited to four shortlisted candidates. PCM melt is a temperature proxy; absorbed solar energy is distinct from prescribed boundary heat. Reference RMSE on redesigned receivers is diagnostic only."}
