"""Discrete robust Pareto screening, not a validated manufacturing optimization."""
from dataclasses import asdict, replace
from itertools import product
import numpy as np
from .finned_receiver import experiment,mesh,HEIGHT,FIN_WIDTHS
from .receiver_assessment import inputs
from .receiver_sensitivity import BASE
from .receiver_geometry import GEOMETRIES,CONTACTS
from .receiver_resolution import _check

# Seven one-factor cases plus all eight corners. No continuous optimum claimed.
DESIGNS={**GEOMETRIES,**{f"t{t}_s{s}_g{g}":{"fin_thickness_mm":float(t),"fin_spacing_mm":float(s),"fin_gap_mm":float(g)}
                          for t,s,g in product((2,4),(16,24),(1,5))}}
OBJECTIVES={"worst_stored_kJ":"max","worst_uniformity_sd_C":"min","worst_melt_proxy":"max","fin_mass_kg":"min"}


def pareto(rows):
    """Strict dominance in objective space; preserve ties and candidate order."""
    if not rows: raise ValueError("No design rows")
    a=np.array([[r[k]*(1 if direction=="min" else -1) for k,direction in OBJECTIVES.items()] for r in rows])
    if not np.isfinite(a).all(): raise ValueError("Nonfinite objectives")
    return [not bool(np.any(np.all(a<=x,axis=1)&np.any(a<x,axis=1))) for x in a]


def _objectives(c,u):
    # Spatial SD weighted by PCM cell masses, not the two-probe temperature difference.
    m=mesh(u);T=np.asarray(c["mesh"]["final_pcm_C"],float)
    weights=m["pcmvol"]
    if T.shape!=weights.shape or not np.isfinite(T).all(): raise RuntimeError("Invalid PCM field")
    mean=np.average(T,weights=weights)
    sd=np.sqrt(np.average((T-mean)**2,weights=weights))
    melt=np.average(np.clip((T-210.)/10.,0.,1.),weights=weights)
    s=c["summary"]
    if abs(melt-s["final_melt_progress_proxy"])>1e-9: raise RuntimeError("Inconsistent melt proxy")
    # Analytic fin mass removes insignificant mesh-summation roundoff from dominance.
    fin_mass=2700*(u.fin_thickness_mm/1000)*sum(FIN_WIDTHS)*(HEIGHT-u.fin_gap_mm/1000)
    if not np.isclose(fin_mass,s["fin_mass_kg"],rtol=1e-12,atol=1e-12): raise RuntimeError("Inconsistent fin mass")
    return {"stored_kJ":s["pcm_stored_kJ"],"uniformity_sd_C":float(sd),"melt_proxy":float(melt),
            "fin_mass_kg":fin_mass,"pcm_volume_L":s["pcm_volume_m3"]*1000,
            "effective_pcm_density_kg_m3":s["effective_pcm_density_kg_m3"],
            "final_mean_C":float(mean),"final_min_C":float(T.min()),"final_max_C":float(T.max()),
            "boundary_energy_kJ":c["series"]["boundary_heat_J"][-1]/1000 if "boundary_heat_J" in c["series"] else None,
            "absorbed_solar_energy_kJ":c["series"]["absorbed_J"][-1]/1000 if "absorbed_J" in c["series"] else None,
            "energy_residual_J":s["max_abs_energy_residual_J"]}


def _case(name,u,previous,key):
    c=previous.get(key)
    # Cache only a full matching prescribed trajectory with identical parameter
    # dictionary and current observation data; otherwise run fresh.
    if c and c.get("name")==name and c.get("inputs")==asdict(u) and c["summary"]["boundary_mode"]=="prescribed_absorber":
        from .external_reference_data import CHARGE
        current=np.asarray(CHARGE[name],float)
        if c["observations"]==[dict(time_s=float(v[0]*60),absorber_C=float(v[1]),lower_pcm_C=float(v[2]),upper_pcm_C=float(v[3])) for v in current]:
            _check(c)
            return c,True
    c=experiment(name,u,prescribed_absorber=True)
    _check(c)
    return c,False


def screen(names=("potatoes","rice"),designs=tuple(DESIGNS),*,previous=None):
    if not names or len(set(names))!=len(names): raise ValueError("Unique experiments required")
    if not designs or len(set(designs))!=len(designs) or "baseline" not in designs or any(d not in DESIGNS for d in designs):
        raise ValueError("Unique known designs including baseline required")
    previous={} if previous is None else previous
    base=inputs(BASE);rows=[];candidates=[];reused=0
    for design in designs:
        results=[]
        for name,contact in product(names,CONTACTS):
            af,fr=CONTACTS[contact]
            u=replace(base,max_step_s=15.,absorber_contact_m2K_W=base.absorber_contact_m2K_W*af,
                      fin_contact_m2K_W=fr,**DESIGNS[design])
            key=f"{name}__{design}__{contact}__5mm"
            c,cached=_case(name,u,previous,key)
            reused+=int(cached)
            metrics=_objectives(c,u)
            row={"design":design,"experiment":name,"contact":contact,"reused":cached,**metrics}
            rows.append(row);results.append(row)
        # Worst-case objective for each metric independently over the scenario set.
        c={"design":design,"fin_thickness_mm":u.fin_thickness_mm,"fin_spacing_mm":u.fin_spacing_mm,
           "fin_clearance_mm":u.fin_gap_mm,"fin_mass_kg":results[0]["fin_mass_kg"],
           "worst_stored_kJ":min(r["stored_kJ"] for r in results),
           "best_stored_kJ":max(r["stored_kJ"] for r in results),
           "worst_uniformity_sd_C":max(r["uniformity_sd_C"] for r in results),
           "worst_melt_proxy":min(r["melt_proxy"] for r in results),
           "worst_case_storage_scenario":min(results,key=lambda r:r["stored_kJ"])["experiment"]+"/"+min(results,key=lambda r:r["stored_kJ"])["contact"],
           "worst_case_uniformity_scenario":max(results,key=lambda r:r["uniformity_sd_C"])["experiment"]+"/"+max(results,key=lambda r:r["uniformity_sd_C"])["contact"],
           "worst_case_melt_scenario":min(results,key=lambda r:r["melt_proxy"])["experiment"]+"/"+min(results,key=lambda r:r["melt_proxy"])["contact"]}
        candidates.append(c)
    flags=pareto(candidates);baseline=next(r for r in candidates if r["design"]=="baseline")
    for r, flag in zip(candidates,flags):
        r["pareto"]=flag
        r["storage_change_from_baseline_kJ"]=r["worst_stored_kJ"]-baseline["worst_stored_kJ"]
        r["sd_change_from_baseline_C"]=r["worst_uniformity_sd_C"]-baseline["worst_uniformity_sd_C"]
        r["mass_change_from_baseline_kg"]=r["fin_mass_kg"]-baseline["fin_mass_kg"]
    # Existing fine-grid cases are a limited numerical check, not used for ranking.
    refinement=[]
    for design,name in product(("baseline","thickness_2","clearance_5"),names):
        if design not in designs:continue
        coarse=next(r for r in rows if r["design"]==design and r["experiment"]==name and r["contact"]=="baseline_contact")
        key=f"{name}__{design}__baseline_contact__2.5mm"
        if key not in previous:continue
        u=replace(base,mesh_mm=2.5,max_step_s=15.,**DESIGNS[design])
        c,valid=_case(name,u,previous,key)
        if not valid:continue
        fine=_objectives(c,u)
        refinement.append({"design":design,"experiment":name,"contact":"baseline_contact",
                           **{k+"_coarse":coarse[k] for k in ("stored_kJ","uniformity_sd_C","melt_proxy")},
                           **{k+"_fine":fine[k] for k in ("stored_kJ","uniformity_sd_C","melt_proxy")}})
    return {"validated":False,"parameters_fitted":False,"source_ci_run":47496312208,
            "objective_directions":OBJECTIVES,"candidate_rows":candidates,"scenario_rows":rows,
            "refinement_rows":refinement,"reused_evaluations":reused,"new_evaluations":len(rows)-reused,
            "base_parameters":asdict(base),
            "limitations":"Discrete candidate screening on 5 mm mesh, prescribed measured absorber conditions from two previously inspected profiles, and two fixed contact assumptions; not a probabilistic robustness guarantee or actual solar charging prediction. Maximize minimum stored PCM energy and minimum final melt-temperature proxy, minimize maximum final spatial mass-weighted temperature SD and aluminium mass. Fixed PCM mass means effective density varies; material properties unchanged. No experimental RMSE is optimized. Exact Pareto dominance on finite candidates, no scalar weights, no continuous optimum. Existing fine-grid subset is diagnostic only, not a mesh-confirmed Pareto front. No independent validation or manufacturing recommendation."}
