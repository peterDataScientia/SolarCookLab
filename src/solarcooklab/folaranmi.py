"""Literature-based approximate reconstruction of Folaranmi 2013, Minna.

No measured response after t=0 enters a forward solve. One effective optical
multiplier is selected using March 6 heating observations only, then frozen.
"""
from dataclasses import asdict
from math import pi
import numpy as np
from .geometry import BoxDesign
from .materials import MATERIALS
from .thermal import ThermalInputs
from .project import run_project
from .performance import compare_curves
from .reference_data import reference_case,SOURCE,URL

TRAIN="2013-03-06"
TEST="2013-03-07"
# Chosen before fitting: exclude late cooling from the calibration objective,
# retain all observations for the full-run comparison.
FIT_END_S=10800.
FACTORS=tuple(round(.5+.125*j,3) for j in range(21))
STAGNATION=[(29,68,623.81,2.5),(29,79,652.12,2.5),(31,81,698.34,2.4),(32,90,701.08,2.0),(33,95,729.11,2.2),(35,103,737.03,2.0),(35,119,740.12,2.0),(34,112,728.45,2.1),(32,110,725.56,2.0)]

def _material(label,name,overrides):
    m=MATERIALS[label];record=m.record()
    props={k:{x:v[x] for x in ("value","source","basis")} for k,v in record["properties"].items() if v is not None}
    for k,v in overrides.items(): props[k]={"value":v,"source":URL,"basis":"Folaranmi 2013 section 3.1"}
    return {"label":name,"description":"Reported values where available; other properties are SolarCookLab catalogue proxies, not measurements of the experimental specimen.","properties":props}

def assumptions():
    return {"source":SOURCE,"reported":{"site":"Minna, Nigeria","latitude":9.58,"longitude":6.33,
         "outer_box_mm":[700,700,400],"sawdust_casing_mm":10,"inner_tray_mm":[600,600,300],
         "aluminium_mm":1,"aluminium_k_W_mK":80,"tray_emissivity":.9,
         "glass_mm":[600,600,4],"glass_gap_mm":40,"fibreglass_mm":50,"fibreglass_k_W_mK":.052,
         "mirror_mm":[700,700,2],"pot_diameter_mm":300,"pot_height_mm":300,"water_kg":2,
         "aperture_m2":.36,"irradiance":"horizontal total solar radiation (section 7.1)"},
        "assumed":{"aperture_model":"P_ap = horizontal irradiance * 0.36 m² * constant effective multiplier",
         "factor_grid":list(FACTORS),"factor_bounds":"sensitivity bounds, not physical optical limits",
         "pot_mass_kg":.4,"pot_cp_J_kgK":900,"pot_convection_area_m2":pi*.3*.3+pi*.15**2,
         "initial_solid_nodes":"ambient at first sample; pot/water initially measured water temperature; initial plate measured for no-load only",
         "boiling_stop_C":100,"pressure_pa":101325,"reflector_angle":"default geometry placeholder; not used to compute power",
         "tray_sidewalls":"included as extra lumped absorber capacity, same temperature as bottom",
         "fibreglass_density_cp":"mineral-wool proxy; conductivity reported",
         "glass_optics":"catalogue proxy; mirror angle/reflectance and DNI/DHI unavailable",
         "omissions":"sawdust casing, tray sidewall radiation/convection as separate nodes, leakage, pot shadowing, handling, tracking, evaporation",
         "geometry_mismatch":"thermal glazing area override; CAD glazing still spans outer footprint. No fabrication reconstruction claim."}}

def build_case(day,factor):
    if not np.isfinite(factor) or factor<=0: raise ValueError("Positive aperture multiplier required")
    empty=day=="2013-03-03"
    if empty:
        rows=[dict(time_s=j*1800,ambient_C=a,plate_C=p,reported_insolation_W_m2=g,wind_m_s=v) for j,(a,p,g,v) in enumerate(STAGNATION)]
        field="plate_C"
    else:
        rows=reference_case(day)["rows"];field="water_C"
    first=rows[0]
    d=BoxDesign(length=600,width=600,height=300,insulation=50,glass=4,absorber=1,reflector_thickness=2,glazing_layers=2,glazing_gap_mm=40)
    materials={"insulation":_material("Mineral wool","Fibreglass proxy",{"conductivity":.052}),
               "absorber":_material("Black-coated aluminium","Reported aluminium tray",{"conductivity":80,"emissivity":.9}),
               "glass":"Soda-lime glass","reflector":"Mirror glass"}
    # 4 side walls, 1 mm thick, nominal catalogue aluminium density and cp.
    extra=4*.6*.3*.001*2700*896
    u=ThermalInputs(ambient_C=first["ambient_C"],initial_C=first["ambient_C"],wind_m_s=first["wind_m_s"],
        water_kg=0 if empty else 2,boiling_C=100.,pot_area_m2=pi*.3*.3+pi*.15**2,glazing_area_m2=.36,
        absorber_extra_capacity_J_K=extra)
    initial={"absorber":first[field]} if empty else {"pot":first[field],"water":first[field]}
    profile={"time_s":[x["time_s"] for x in rows],"ambient_C":[x["ambient_C"] for x in rows],"wind_m_s":[x["wind_m_s"] for x in rows],
        "aperture_W":[x["reported_insolation_W_m2"]*.36*factor for x in rows]}
    p={"schema_version":1,"name":f"Folaranmi {day} approximate thermal reconstruction","design":asdict(d),
       "materials":materials,"thermal_inputs":asdict(u),"stages":[{"name":"Recorded heating and cooling","profile":profile,
       "profile_source":SOURCE+f"; horizontal irradiance x 0.36 m² x assumed factor {factor:g}; not measured aperture power",
       "initial_temperatures_C":initial}]}
    return p,rows,field

def evaluate(day,factor,role):
    p,rows,field=build_case(day,factor)
    run=run_project(p);stage=run["stages"][0];series=stage["series"];summary=stage["summary"]
    pred="absorber_C" if field=="plate_C" else "water_C"
    report=compare_curves([x["time_s"] for x in rows],[x[field] for x in rows],series["time_s"],series[pred],source=SOURCE+f"; {day}",case_role=role)
    report["rows"]=[dict(x,initial_condition=x["time_s"]==0) for x in report["rows"]]
    # Exclude initial boundary from error metrics: it is supplied, not predicted.
    valid=[x for x in report["rows"] if x["time_s"]>0]
    if len(valid)<2: raise RuntimeError("Fewer than two noninitial predictions")
    errors=np.array([x["residual_C"] for x in valid])
    report["noninitial_rmse_C"]=float(np.sqrt(np.mean(errors**2)))
    report["noninitial_mae_C"]=float(np.mean(abs(errors)))
    report["noninitial_bias_C"]=float(np.mean(errors))
    report["noninitial_matched"]=len(valid)
    report["noninitial_total"]=len(rows)-1
    report["boiling_reached"]=summary["boiling_reached"]
    report["gap_screening_flags"]=(summary["gap_diagnostics"] or {}).get("screening_flags",[])
    return {"day":day,"factor":factor,"report":report,"project":p,"series":series,"summary":summary,"observations":rows,"field":field}

def calibrate_and_check():
    grid=[]
    p,rows,field=build_case(TRAIN,1.)
    # Use only first 3 hours of calibration data; do not fit cooling or test day.
    selected=[j for j,x in enumerate(rows) if 0<x["time_s"]<=FIT_END_S]
    for factor in FACTORS:
        case,obs,_=build_case(TRAIN,factor)
        profile=case["stages"][0]["profile"]
        for k in profile: profile[k]=profile[k][:selected[-1]+1]
        result=run_project(case)["stages"][0]
        series=result["series"];times=np.array([obs[j]["time_s"] for j in selected])
        if series["time_s"][-1]+1e-6<times[-1]:
            grid.append({"factor":factor,"rmse_C":None,"reason":"stopped before end of fit window"});continue
        pred=np.interp(times,series["time_s"],series["water_C"])
        rmse=float(np.sqrt(np.mean((pred-np.array([obs[j]["water_C"] for j in selected]))**2)))
        grid.append({"factor":factor,"rmse_C":rmse,"reason":None})
    feasible=[x for x in grid if x["rmse_C"] is not None]
    if not feasible: raise RuntimeError("No factor completed fit window")
    best=min(feasible,key=lambda x:(x["rmse_C"],x["factor"]))
    factor=best["factor"]
    return {"validated":False,"source":SOURCE,"assumptions":assumptions(),"fit_day":TRAIN,"test_day":TEST,
        "fit_end_s":FIT_END_S,"fit_points":len(selected),"factor":factor,"fit_rmse_C":best["rmse_C"],
        "factor_at_search_boundary":factor in (FACTORS[0],FACTORS[-1]),"grid":grid,
        "uncalibrated_train":evaluate(TRAIN,1.,"calibration"),
        "uncalibrated_test":evaluate(TEST,1.,"held_out"),
        "calibrated_train":evaluate(TRAIN,factor,"calibration"),
        "held_out_test":evaluate(TEST,factor,"held_out"),
        "no_load_transfer":evaluate("2013-03-03",factor,"held_out"),
        "limitations":"One fitted effective optical multiplier, not separately identified optics. Held-out day is same cooker, already published; not external validation. Large glazing gap is outside conservative aspect-ratio screen. Heating/cooling discrepancies retained."}
