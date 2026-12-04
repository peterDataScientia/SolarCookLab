"""Independent reference calculation audit, not thermal-network validation."""
import numpy as np
from .performance import fit_standardized_power
from .external_reference_data import EPA,CHARGE,COOK,CHARGE_FIELDS,COOK_FIELDS,EPA_SOURCE,SALT_SOURCE

def salt_enthalpy_kJ_kg(temp_C):
    """Integrate authors' apparent cp (nominal Celsius boundaries in workbook).
    Fusion is already embedded; do not add Table 1 latent heat again.
    Reference 0 C; not a general material property model.
    """
    t=np.asarray(temp_C,dtype=float)
    if not np.isfinite(t).all(): raise ValueError("Nonfinite temperature")
    return .75*t+3.35*np.maximum(t-110,0)-2.7*np.maximum(t-120,0)+10.6*np.maximum(t-210,0)-10.4*np.maximum(t-220,0)

def epa_audit():
    area={"panel":.2869,"box":.5247,"parabolic":.8659}
    published={"panel":25,"box":65,"parabolic":198}
    result={}
    for name,rows in EPA.items():
        x,y=np.asarray(rows).T
        fit=fit_standardized_power(x,y)
        result[name]={"observations":len(rows),"intercept_area_m2":area[name],**fit,
            "efficiency_at_50_pct":100*fit["power_at_50_W"]/(700*area[name]),
            "published_P50_W":published[name],
            "rows":[{"delta_T_C":float(a),"standardized_power_W":float(b)} for a,b in rows]}
    return {"source":EPA_SOURCE,"validated":False,"certified":False,"cases":result,
            "limitations":"Processed data; cannot re-screen original weather or reconstruct full thermal transients. Mean-fit CI is separately defined, not reproduced published CI."}

def salt_audit():
    published={"potatoes":(6440.80,730.13,291.20),"rice":(5331.13,720.15,280.32)}
    result={}
    for name,rows in CHARGE.items():
        a=np.array(rows);t=a[:,0]*60;lo=a[:,2];hi=a[:,3];g=a[:,-1]
        H=salt_enthalpy_kJ_kg(lo)+salt_enthalpy_kJ_kg(hi)
        useful=salt_enthalpy_kJ_kg(np.maximum(lo,210))+salt_enthalpy_kJ_kg(np.maximum(hi,210))-2*salt_enthalpy_kJ_kg(210)
        incident=float(np.sum(np.diff(t)*(g[:-1]+g[1:])/2)*1.13/1000)
        # One kg assigned to each probe region, exactly as authors' estimate.
        stored=float(H[-1]-H[0]);pub_inc,pub_stored,pub_useful=published[name]
        result[name]={"charging_observations":len(rows),"cooking_observations":len(COOK[name]),"charge_duration_min":float(a[-1,0]),
            "final_absorber_C":float(a[-1,1]),"final_lower_C":float(lo[-1]),"final_upper_C":float(hi[-1]),
            "stored_kJ":stored,"above_210_kJ":float(useful[-1]),"published_stored_kJ":pub_stored,
            "published_above_210_kJ":pub_useful,"incident_trapezoid_kJ":incident,"published_incident_kJ":pub_inc,
            "incident_difference_pct":100*(incident/pub_inc-1),"storage_efficiency_trapezoid_pct":100*stored/incident,
            "storage_efficiency_published_denominator_pct":100*stored/pub_inc,
            "charge":[dict(zip(CHARGE_FIELDS,row))|{"estimated_storage_gain_kJ":float(H[j]-H[0])} for j,row in enumerate(rows)],
            "cook":[dict(zip(COOK_FIELDS,row)) for row in COOK[name]]}
    return {"source":SALT_SOURCE,"validated":False,"cases":result,
        "geometry":{"dish_diameter_m":1.2,"dish_area_m2":1.13,"pcm_mass_kg":2,"nominal_pcm_depth_m":.08,
                    "fin_count":5,"fin_thickness_m":.003,"fin_widths_m":[.085,.115,.13,.115,.085],
                    "nominal_probe_lower_from_absorber_m":.01,"upper_probe_below_cooking_base_m":.02,
                    "composition_as_reported":"60:40 mol% NaNO3:KNO3; not assumed to be conventional mass ratio"},
        "limitations":"Two equal-mass probe regions, not measured volume-average enthalpy. Table 2 apparent cp includes both transitions. Trapezoidal incident energy over recorded 110 min differs from Table 5; retain both without claiming author error. Different concentrated architecture, not box cooker; no transient prediction, geometry-resolved fins or validated high-temperature model."}
