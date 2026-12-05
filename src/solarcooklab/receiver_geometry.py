"""One-factor receiver geometry sensitivity crossed with frozen contact assumptions."""
from dataclasses import asdict, replace
import numpy as np
from .finned_receiver import experiment, HEIGHT
from .receiver_assessment import inputs
from .receiver_sensitivity import BASE
from .receiver_resolution import _check, phase_residuals, _stats

GEOMETRIES = {
    "baseline": {},
    "thickness_2": {"fin_thickness_mm": 2.},
    "thickness_4": {"fin_thickness_mm": 4.},
    "spacing_16": {"fin_spacing_mm": 16.},
    "spacing_24": {"fin_spacing_mm": 24.},
    "clearance_1": {"fin_gap_mm": 1.},
    "clearance_5": {"fin_gap_mm": 5.},
}
CONTACTS = {"baseline_contact": (1.,0.), "alternative_contact": (.5,.005)}


def _metrics(case):
    rr, _, gg = phase_residuals(case)
    s = case["summary"]; p = case["pathways"]
    u = case["inputs"]
    paths = {(r["source"],r["destination"]):r["net_kJ"] for r in p["paths"]}
    fin = paths.get(("lower_fin","upper_fin"),0.)
    pcm = paths.get(("lower_pcm","upper_pcm"),0.)
    return {"fin_thickness_mm":u["fin_thickness_mm"],"fin_spacing_mm":u["fin_spacing_mm"],
            "fin_clearance_mm":u["fin_gap_mm"],"fin_height_mm":HEIGHT*1000-u["fin_gap_mm"],
            "fin_mass_kg":s["fin_mass_kg"],"pcm_mass_kg":u["pcm_mass_kg"],
            "pcm_volume_L":s["pcm_volume_m3"]*1000,"effective_pcm_density_kg_m3":s["effective_pcm_density_kg_m3"],
            "probe_x_mm":s["probe_x_m"]*1000,"cut_z_mm":p["cut_z_m"]*1000,
            "pcm_rmse_C":_stats([r["residual_C"] for r in rr])["rmse_C"],
            "lower_rmse_C":case["metrics"]["lower_pcm_C"]["rmse_C"],
            "upper_rmse_C":case["metrics"]["upper_pcm_C"]["rmse_C"],
            "gradient_bias_C":_stats([r["residual_C"] for r in gg])["bias_C"],
            "gradient_rmse_C":_stats([r["residual_C"] for r in gg])["rmse_C"],
            "final_lower_minus_upper_C":case["series"]["lower_pcm_C"][-1]-case["series"]["upper_pcm_C"][-1],
            "pcm_stored_kJ":s["pcm_stored_kJ"],"boundary_energy_kJ":p["boundary_energy_kJ"],
            "fin_crossing_kJ":fin,"pcm_crossing_kJ":pcm,
            "final_melt_progress_proxy":s["final_melt_progress_proxy"],
            "energy_residual_J":s["max_abs_energy_residual_J"],
            "pathway_closure_error_J":p["max_abs_group_closure_error_J"]}


def audit(names=("potatoes","rice"), geometries=tuple(GEOMETRIES), *, refine=True):
    if not names or len(set(names))!=len(names):
        raise ValueError("Unique experiments required")
    if not geometries or len(set(geometries))!=len(geometries) or "baseline" not in geometries:
        raise ValueError("Unique geometries including baseline required")
    if any(g not in GEOMETRIES for g in geometries):
        raise ValueError("Unknown geometry")
    base = inputs(BASE)
    rows, interactions, refinement, cases = [], [], [], {}
    for name in names:
        cache={}
        def run(g, contact, mm):
            key=(g,contact,mm)
            if key not in cache:
                af,fr=CONTACTS[contact]
                u=replace(base,mesh_mm=mm,max_step_s=15.,absorber_contact_m2K_W=base.absorber_contact_m2K_W*af,
                          fin_contact_m2K_W=fr,**GEOMETRIES[g])
                c=experiment(name,u,prescribed_absorber=True,pathway_step_s=10.)
                _check(c)
                cache[key]=c
            return cache[key]
        def predictions(c):
            return {(r["field"],r["time_s"]):r["predicted_C"] for r in c["matched"]}
        for contact in CONTACTS:
            ref=run("baseline",contact,5.)
            refm=_metrics(ref)
            for g in geometries:
                c=run(g,contact,5.)
                _check(c,ref)
                m=_metrics(c)
                cases[f"{name}__{g}__{contact}__5mm"]=c
                rows.append({"experiment":name,"geometry":g,"contact":contact,"mesh_mm":5.,
                             "absorber_contact_m2K_W":c["inputs"]["absorber_contact_m2K_W"],
                             "fin_contact_m2K_W":c["inputs"]["fin_contact_m2K_W"],**m,
                             "delta_rmse_from_same_contact_baseline_C":m["pcm_rmse_C"]-refm["pcm_rmse_C"],
                             "delta_gradient_bias_C":m["gradient_bias_C"]-refm["gradient_bias_C"],
                             "delta_stored_kJ":m["pcm_stored_kJ"]-refm["pcm_stored_kJ"]})
        # Difference-in-differences of matched predictions; geometry-contact coupling,
        # not an uncertainty interval or independent experimental effect.
        for g in geometries:
            if g=="baseline": continue
            a,b,c,d=(predictions(run(x,y,5.)) for x,y in ((g,"alternative_contact"),("baseline","alternative_contact"),
                    (g,"baseline_contact"),("baseline","baseline_contact")))
            for f in ("lower_pcm_C","upper_pcm_C"):
                e=[a[k]-b[k]-c[k]+d[k] for k in a if k[0]==f]
                interactions.append({"experiment":name,"geometry":g,"field":f,**_stats(e)})
        # Prespecified refinement subset, not chosen by fitting observed errors.
        if refine:
            for g in ("baseline","thickness_2","clearance_5"):
                if g not in geometries: continue
                contact="baseline_contact"
                a,b=run(g,contact,5.),run(g,contact,2.5)
                _check(b,a)
                pa,pb=predictions(a),predictions(b)
                cases[f"{name}__{g}__{contact}__2.5mm"]=b
                refinement.append({"experiment":name,"geometry":g,"contact":contact,
                    "coarse_mesh_mm":5.,"fine_mesh_mm":2.5,
                    "coarse_pcm_rmse_C":_metrics(a)["pcm_rmse_C"],"fine_pcm_rmse_C":_metrics(b)["pcm_rmse_C"],
                    "coarse_gradient_bias_C":_metrics(a)["gradient_bias_C"],"fine_gradient_bias_C":_metrics(b)["gradient_bias_C"],
                    "mesh_prediction_rmse_C":_stats([pa[k]-pb[k] for k in pa])["rmse_C"],
                    "fine_energy_residual_J":b["summary"]["max_abs_energy_residual_J"]})
    return {"validated":False,"parameters_fitted":False,"source_ci_run":47495757866,
            "base_parameters":asdict(base),"geometries":{g:GEOMETRIES[g] for g in geometries},
            "contacts":{k:{"absorber_factor":a,"fin_resistance_m2K_W":f} for k,(a,f) in CONTACTS.items()},
            "rows":rows,"interactions":interactions,"refinement":refinement,"cases":cases,
            "limitations":"Five rectangular fins with fixed widths, fixed PCM mass and unchanged material properties; thickness changes metal volume, clearance changes height together (top remains attached), spacing repositions fins. Effective PCM density varies with available volume; not a fixed-density fill comparison. Same absolute nominal probe x=10 mm; reject clamping. Hypothetical geometry variants compared to reference observations only as diagnostics, not experimental data for redesigned receivers. Two pre-existing contact assumptions crossed with geometry; no parameter fit. Prescribed absorber, no solar performance prediction, no full CFD or independent validation. Heat-path split nearest 40 mm can vary across geometries."}
