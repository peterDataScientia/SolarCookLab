"""PCM effective-property sensitivity, not a physical fin or composite model."""
from copy import deepcopy
from dataclasses import asdict,replace
from itertools import product
from math import isfinite
from .geometry import BoxDesign
from .storage import StorageSpec,preset,PRESETS
from .project import load_project,run_project
MAX_CASES=48

def _axis(values,name,lo,hi):
    vals=list(values)
    if not vals or any(isinstance(x,bool) or not isinstance(x,(int,float)) or not isfinite(x) or not lo<=x<=hi for x in vals):
        raise ValueError(f"Invalid {name}; expected {lo}–{hi}")
    return sorted(set(vals))

def _metrics(res):
    if len(res["stages"])!=2: raise RuntimeError("Expected both operating stages")
    day,night=res["stages"]
    a,b=day["summary"],night["summary"]
    if "water_C" not in night["series"]: raise ValueError("Positive evening water load required")
    residual=max(x["summary"]["max_abs_energy_residual_J"] for x in res["stages"])
    storage_residual=max(x["summary"]["storage_diagnostics"]["max_abs_storage_residual_J"] for x in res["stages"])
    if max(residual,storage_residual)>.1: raise RuntimeError("Energy closure exceeds 0.1 J")
    sd=a["storage_diagnostics"]; nd=b["storage_diagnostics"]
    flags=[flag for stage in res["stages"] for flag in (stage["summary"]["gap_diagnostics"] or {}).get("screening_flags",[])]
    return {"peak_water_C":max(night["series"]["water_C"]),"final_water_C":b["final_temperature_C"]["water"],
        "water_gain_kJ":b["water_sensible_gain_J"]/1000,"evening_duration_s":b["duration_s"],
        "boiling_reached":b["boiling_reached"],"boiling_time_s":b["boiling_time_s"],
        "day_stored_kJ":sd["net_energy_change_J"]/1000,"evening_released_kJ":-nd["net_energy_change_J"]/1000,
        "net_return_to_absorber_kJ":(nd["gross_return_to_absorber_J"]-nd["gross_charge_from_absorber_J"])/1000,
        "charged_liquid_fraction":sd.get("final_liquid_fraction"),"final_liquid_fraction":nd.get("final_liquid_fraction"),
        "latent_released_kJ":-nd["latent_energy_change_J"]/1000 if "latent_energy_change_J" in nd else None,
        "max_sampled_gradient_K":sd["max_sampled_gradient_K"],
        "energy_residual_J":residual,"storage_residual_J":storage_residual,"gap_screening_flags":flags}

def search_pcm(project,conductivity_factors,melting_midpoints_C,thicknesses_mm,*,reference_label="Iringa granite (UG)",max_storage_mass_kg=None,progress=None):
    """Compare each effective PCM scenario to an equal-mass sensible slab.

    Both phase conductivities are scaled, with all other module properties fixed.
    Midpoint shifts preserve the original transition width. No actual material
    formulation, fin mass, latent dilution or cost inference.
    """
    base=load_project(project)
    if not base.get("storage"): raise ValueError("PCM storage project required")
    pcm=StorageSpec(**base["storage"])
    if not pcm.is_pcm: raise ValueError("PCM storage project required")
    if reference_label not in PRESETS: raise ValueError("Unknown sensible reference")
    if len(base["stages"])!=2: raise ValueError("Requires two stages")
    day,night=base["stages"]
    load=base["thermal_inputs"]["water_kg"]
    if day.get("thermal_overrides",{}).get("water_kg",load)!=0 or night.get("thermal_overrides",{}).get("water_kg",load)<=0 or any(night["profile"]["aperture_W"]):
        raise ValueError("Requires empty daytime charging and loaded dark evening")
    if any(any(k.startswith("storage_") for k in stage.get("initial_temperatures_C",{})) for stage in base["stages"]):
        raise ValueError("Use common initial temperature, not per-cell storage overrides, for comparisons")
    factors=_axis(conductivity_factors,"conductivity factor",1,100)
    mids=_axis(melting_midpoints_C,"melting midpoint",-39,249)
    depths=_axis(thicknesses_mm,"thickness",1,500)
    count=len(factors)*len(mids)*len(depths)
    if count>MAX_CASES: raise ValueError(f"Maximum {MAX_CASES} PCM cases, requested {count}")
    if max_storage_mass_kg is not None and (isinstance(max_storage_mass_kg,bool) or not isfinite(max_storage_mass_kg) or max_storage_mass_kg<=0):
        raise ValueError("Invalid storage mass limit")
    d=BoxDesign(**base["design"])
    half=(pcm.liquidus_C-pcm.solidus_C)/2
    rows=[];excluded=[];projects={};references={}
    for j,(factor,mid,depth) in enumerate(product(factors,mids,depths),1):
        key=f"P{j:03d}"
        row={"id":key,"conductivity_factor":factor,"melting_midpoint_C":mid,"thickness_mm":depth}
        try:
            spec=replace(pcm,thickness_mm=depth,solidus_C=mid-half,liquidus_C=mid+half,
                conductivity_W_mK=pcm.conductivity_W_mK*factor,liquid_k_W_mK=pcm.liquid_k_W_mK*factor,
                basis=pcm.basis+"; hypothetical effective conductivity and melting-range sensitivity, not a measured formulation")
            mass=spec.mass(d)
            row.update(storage_mass_kg=mass,solid_k_W_mK=spec.conductivity_W_mK,liquid_k_W_mK=spec.liquid_k_W_mK,
                       solidus_C=spec.solidus_C,liquidus_C=spec.liquidus_C)
            if max_storage_mass_kg is not None and mass>max_storage_mass_kg:
                raise ValueError("Storage mass limit")
            # Same mass and operating conditions; geometry can differ due to density.
            ref=preset(reference_label,cells=spec.cells,upper_contact_m2K_W=spec.upper_contact_m2K_W,lower_contact_m2K_W=spec.lower_contact_m2K_W)
            ref=replace(ref,thickness_mm=mass/(ref.density_kg_m3*d.aperture_area_m2)*1000)
            ref.validate_design(d)
            if depth not in references:
                rp=deepcopy(base);rp["storage"]=asdict(ref)
                references[depth]={"metrics":_metrics(run_project(rp)),"project":rp,"mass_kg":ref.mass(d)}
            rm=references[depth]["metrics"]
            p=deepcopy(base);p["storage"]=asdict(spec)
            m=_metrics(run_project(p))
            same_duration=abs(m["evening_duration_s"]-rm["evening_duration_s"])<1e-6
            row.update(m,reference_peak_C=rm["peak_water_C"],reference_final_C=rm["final_water_C"],
                reference_boiling_reached=rm["boiling_reached"],reference_duration_s=rm["evening_duration_s"],
                reference_gap_flags=rm["gap_screening_flags"],reference_water_gain_kJ=rm["water_gain_kJ"],
                reference_thickness_mm=ref.thickness_mm,
                same_duration=same_duration,delta_final_C=m["final_water_C"]-rm["final_water_C"] if same_duration else None,
                delta_water_gain_kJ=m["water_gain_kJ"]-rm["water_gain_kJ"] if same_duration else None)
            rows.append(row);projects[key]=p
        except (ValueError,RuntimeError,TypeError,KeyError) as exc:
            excluded.append({**row,"reason":str(exc)})
        finally:
            if progress: progress(j,count)
    def rank(x):
        return (bool(x["gap_screening_flags"]),-x["peak_water_C"],x["boiling_time_s"] if x["boiling_reached"] else float("inf"),x["storage_mass_kg"],x["id"])
    rows.sort(key=rank)
    best=next((x["id"] for x in rows if not x["gap_screening_flags"]),None)
    return {"validated":False,"basis":"hypothetical effective-property sensitivity; no explicit fins or material formulation",
            "reference_material":reference_label,"grid_size":count,"evaluated":len(rows),"excluded":excluded,"ranking":rows,
            "best_screened_id":best,"projects":projects,"references":list(references.values())}
