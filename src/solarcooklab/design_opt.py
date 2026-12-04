"""Bounded factorial optimization of coupled storage, wall and night cover.

All candidates receive the same prescribed aperture power, not the same DNI.
Optics are held fixed deliberately; rerun optical design for a selected candidate.
"""
from copy import deepcopy
from dataclasses import asdict,replace
from itertools import product
from math import isfinite
from .geometry import BoxDesign
from .materials import resolve_material,custom_material
from .project import load_project,run_project
from .storage import StorageSpec
from .cover import CoverSpec

MAX_CANDIDATES=96

def component_masses(d,materials,storage=None,cover=None):
    l,w,h,t,g,b,ref=(v/1000 for v in (d.length,d.width,d.height,d.insulation,d.glass,d.absorber,d.reflector_thickness))
    A=l*w; Ao=(l+2*t)*(w+2*t)
    volumes={"insulation":Ao*(h+t)-A*h,"absorber":A*b,
             "glass":Ao*g*d.glazing_layers,"reflector":(l+2*t)*w*ref}
    masses={}
    for key,vol in volumes.items():
        value=materials[key]
        mat=custom_material(key,value) if isinstance(value,dict) else resolve_material(key,value)
        masses[key]=vol*mat.density.value
    masses["storage"]=0. if storage is None else storage.mass(d)
    masses["cover"]=0. if cover is None else cover.record(d)["mass_kg"]
    return masses

def _price(prices,role,label,mass):
    if not mass: return 0.
    key=f"{role}:{label}"
    if key not in prices: raise ValueError(f"Missing price per kg: {key}")
    price=prices[key]
    if isinstance(price,bool) or not isinstance(price,(float,int)) or not isfinite(price) or price<0:
        raise ValueError(f"Invalid price per kg: {key}")
    return price*mass

def pareto(rows,cost=False):
    """Minimize mass/cost and maximize achieved evening peak water temperature."""
    def vector(r):
        return (-r["peak_water_C"],r["total_mass_kg"])+((r["material_cost"],) if cost else ())
    vectors=[vector(r) for r in rows]
    return [row["id"] for j,row in enumerate(rows) if not any(
        all(a<=b for a,b in zip(v,vectors[j])) and any(a<b for a,b in zip(v,vectors[j]))
        for k,v in enumerate(vectors) if k!=j)]

def optimize_project(base,storage_options,cover_options,wall_thicknesses,wall_materials=None,
                     *,max_mass_kg=None,prices=None,max_cost=None,cover_initial_C=20.,progress=None):
    """Exhaustively evaluate finite user grid. No global-optimality claim.

    Require empty daytime charging and loaded dark evening. Rank by peak sampled
    water temperature, then earliest boiling event (if tied), mass and cost.
    No extrapolation after threshold termination. Cost covers only wall/storage/cover.
    """
    base=load_project(base)
    if len(base["stages"])!=2 or base.get("storage") is not None or base.get("cover") is not None:
        raise ValueError("Optimizer requires an uncovered, storage-free two-stage base project")
    day,night=base["stages"]
    if any(x.get("cover_on",False) for x in (day,night)):
        raise ValueError("Base must not have an active cover")
    default_load=base["thermal_inputs"]["water_kg"]
    if day.get("thermal_overrides",{}).get("water_kg",default_load)!=0 or night.get("thermal_overrides",{}).get("water_kg",default_load)<=0:
        raise ValueError("Optimizer requires empty daytime charging and a positive evening water load")
    if any(v!=0 for v in night["profile"]["aperture_W"]):
        raise ValueError("Evening stage must have zero aperture power")
    if not isfinite(cover_initial_C) or not -50<=cover_initial_C<=300: raise ValueError("Invalid cover installation temperature")
    for name,v in (("mass limit",max_mass_kg),("cost limit",max_cost)):
        if v is not None and (isinstance(v,bool) or not isfinite(v) or v<=0): raise ValueError(f"Invalid {name}")
    if max_cost is not None and prices is None: raise ValueError("Budget requires complete user prices")
    if prices is not None and not isinstance(prices,dict): raise ValueError("Prices must be an object")
    walls=wall_materials if wall_materials is not None else [base["materials"]["insulation"]]
    storage_options=list(storage_options);cover_options=list(cover_options);wall_thicknesses=list(wall_thicknesses);walls=list(walls)
    n=len(storage_options)*len(cover_options)*len(wall_thicknesses)*len(walls)
    if not 1<=n<=MAX_CANDIDATES: raise ValueError(f"Grid requires 1–{MAX_CANDIDATES} candidates; got {n}")
    rows=[]; projects={}; excluded=[]
    for idx,(st,cv,wall,mat) in enumerate(product(storage_options,cover_options,wall_thicknesses,walls),1):
        key=f"D{idx:03d}"
        try:
            if st is not None and not isinstance(st,StorageSpec): raise ValueError("Invalid storage option")
            if cv is not None and not isinstance(cv,CoverSpec): raise ValueError("Invalid cover option")
            d=replace(BoxDesign(**base["design"]),insulation=float(wall))
            if not 5<=d.insulation<=200: raise ValueError("Wall thickness outside 5–200 mm")
            p=deepcopy(base);p["design"]=asdict(d);p["materials"]["insulation"]=mat
            if st is not None:
                st.validate_design(d);p["storage"]=asdict(st)
            if cv is not None:
                p["cover"]=asdict(cv);p["stages"][1]["cover_on"]=True
                p["stages"][1].setdefault("initial_temperatures_C",{})["cover"]=cover_initial_C
            mass=component_masses(d,p["materials"],st,cv);total=sum(mass.values())
            wall_label=mat["label"] if isinstance(mat,dict) else mat
            cost=None if prices is None else (
                _price(prices,"wall",wall_label,mass["insulation"])+
                _price(prices,"storage",st.label if st else "",mass["storage"])+
                _price(prices,"cover",cv.label if cv else "",mass["cover"]))
            row={"id":key,"wall_material":wall_label,"wall_mm":d.insulation,
                 "storage_material":st.label if st else "None","storage_mm":st.thickness_mm if st else 0.,
                 "storage_model":"enthalpy" if st and st.is_pcm else "sensible" if st else "none",
                 "cover_material":cv.label if cv else "None","cover_mm":cv.thickness_mm if cv else 0.,
                 "total_mass_kg":total,"storage_mass_kg":mass["storage"],"cover_mass_kg":mass["cover"],
                 "wall_mass_kg":mass["insulation"],"material_cost":cost}
            if max_mass_kg is not None and total>max_mass_kg:
                excluded.append({**row,"reason":"mass limit"});continue
            if max_cost is not None and cost>max_cost:
                excluded.append({**row,"reason":"budget limit"});continue
            res=run_project(p);evening=res["stages"][-1];summ=evening["summary"]
            if len(res["stages"])!=2 or "water_C" not in evening["series"]: raise RuntimeError("No evening water result")
            residual=max(x["summary"]["max_abs_energy_residual_J"] for x in res["stages"])
            if residual>.1: raise RuntimeError("Energy residual exceeds 0.1 J")
            if not all(isfinite(v) for v in evening["series"]["water_C"]): raise RuntimeError("Nonfinite water temperature")
            flags=[flag for stage in res["stages"] for flag in (stage["summary"]["gap_diagnostics"] or {}).get("screening_flags",[])]
            row.update(peak_water_C=max(evening["series"]["water_C"]),final_water_C=summ["final_temperature_C"]["water"],
                       evening_duration_s=summ["duration_s"],boiling_reached=summ["boiling_reached"],
                       boiling_time_s=summ["boiling_time_s"],water_gain_kJ=summ["water_sensible_gain_J"]/1000,
                       nighttime_top_loss_kJ=summ["signed_top_loss_J"]/1000,nighttime_wall_loss_kJ=summ["signed_wall_loss_J"]/1000,
                       energy_residual_J=residual,gap_screening_flags=flags)
            rows.append(row);projects[key]=res["project"]
        except (ValueError,RuntimeError,TypeError,KeyError) as exc:
            excluded.append({"id":key,"reason":str(exc)})
        finally:
            if progress is not None: progress(idx,n)
    eligible=[x for x in rows if not x["gap_screening_flags"]]
    front=set(pareto(eligible,prices is not None))
    for row in rows: row["pareto"]=row["id"] in front
    rows.sort(key=lambda x:(bool(x["gap_screening_flags"]),-x["peak_water_C"],x["boiling_time_s"] if x["boiling_reached"] else float("inf"),x["total_mass_kg"],x["material_cost"] or 0,x["id"]))
    return {"validated":False,"objective":"maximize sampled evening peak water temperature; minimize modeled dry component mass and optional wall/storage/cover material cost",
            "fixed_aperture_profile":True,"cost_scope":"wall, storage, cover raw material only",
            "grid_size":n,"evaluated":len(rows),"excluded":excluded,"ranking":rows,
            "pareto_ids":[x["id"] for x in rows if x["pareto"]],"projects":projects,
            "best_thermal_id":eligible and next(x["id"] for x in rows if not x["gap_screening_flags"]) or None}
