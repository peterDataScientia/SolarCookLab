"""Retrospective multi-condition model discrepancy assessment.

The test day was previously inspected; this is not a blind external validation.
GHI decomposition and ideal reflector capture are exploratory optical scenarios.
"""
from copy import deepcopy
import numpy as np
import pandas as pd
from pvlib.solarposition import get_solarposition
from pvlib.irradiance import erbs
from scipy.optimize import least_squares
from .folaranmi import build_case,TRAIN,TEST,assumptions
from .project import run_project
from .performance import compare_curves

NOLOAD="2013-03-03"
NAMES=("reflector_capture_fraction","extra_air_loss_W_K","pot_solar_share")
LOW=np.array([0.,0.,0.])
HIGH=np.array([1.,8.,.30])
def optical_profile(day,rows):
    times=pd.DatetimeIndex(pd.Timestamp(day+" 10:00:00",tz="Africa/Lagos")+pd.to_timedelta([x["time_s"] for x in rows],unit="s"))
    pos=get_solarposition(times,9.58,6.33)
    ghi=np.array([x["reported_insolation_W_m2"] for x in rows])
    components=erbs(pd.Series(ghi,index=times),pos.zenith,times)
    # Mirror area 0.49 m², catalogue reflectance proxy 0.896. DNI normal to beam
    # is an upper bound on illumination of a flat mirror, not actual tracking.
    return ghi*.36,np.asarray(components["dni"])*.49*.896

def prepare(day):
    p,obs,field=build_case(day,1.)
    direct,mirror=optical_profile(day,obs)
    return p,obs,field,direct,mirror

def predict(prepared,params):
    p,obs,field,direct,mirror=prepared
    p=deepcopy(p)
    capture,leak,share=map(float,params)
    p["thermal_inputs"].update(air_leak_W_K=leak,pot_solar_share=share,evaporation_enabled=field=="water_C")
    stage=p["stages"][0]
    stage["profile"]["aperture_W"]=(direct+capture*mirror).tolist()
    stage["profile_source"]="Reported GHI plus Erbs-estimated DNI times mirror area, proxy reflectance and fitted effective capture. No measured tracking."
    result=run_project(p)["stages"][0]
    series=result["series"];field_pred="water_C" if field=="water_C" else "absorber_C"
    return p,result,field_pred

def errors(prepared,params):
    p,res,field_pred=predict(prepared,params)
    _,obs,field,*_=prepared
    ts=np.array([x["time_s"] for x in obs[1:]])
    ys=np.array([x[field] for x in obs[1:]])
    ss=np.array(res["series"]["time_s"])
    vals=np.interp(ts,ss,res["series"][field_pred])
    e=vals-ys
    # Fixed-size residual for bounded fitting; missing predictions receive a
    # penalty, never treated as valid observations or extrapolated in reports.
    e[ts>ss[-1]+1e-6]=50+(ts[ts>ss[-1]+1e-6]-ss[-1])/3600
    return e

def evaluate(day,prepared,params,role):
    p,result,field_pred=predict(prepared,params)
    _,obs,field,*_=prepared
    ss=result["series"];summary=result["summary"]
    report=compare_curves([x["time_s"] for x in obs],[x[field] for x in obs],ss["time_s"],ss[field_pred],source="Folaranmi 2013; "+day,case_role=role)
    e=np.array([x["residual_C"] for x in report["rows"] if x["time_s"]>0])
    report.update(noninitial_rmse_C=float(np.sqrt(np.mean(e**2))),noninitial_mae_C=float(np.mean(abs(e))),noninitial_bias_C=float(np.mean(e)),noninitial_matched=len(e),noninitial_total=len(obs)-1,
                  gap_screening_flags=(summary["gap_diagnostics"] or {}).get("screening_flags",[]))
    return {"day":day,"project":p,"observations":obs,"field":field,"series":ss,"summary":summary,"report":report}

def assess():
    train=prepare(TRAIN);empty=prepare(NOLOAD)
    def objective(x): return np.r_[errors(train,x),errors(empty,x)]
    fit=least_squares(objective,[.5,2.,.15],bounds=(LOW,HIGH),x_scale=HIGH,diff_step=.002,max_nfev=40,ftol=1e-6)
    # Dimensionless parameter scaling makes SVD a local sensitivity diagnostic,
    # not a confidence interval or proof of global identifiability.
    sv=np.linalg.svd(fit.jac*HIGH[None,:],compute_uv=False)
    result={"validated":False,"fit_days":[TRAIN,NOLOAD],"retrospective_test_day":TEST,
            "parameters":dict(zip(NAMES,map(float,fit.x))),"bounds":dict(zip(NAMES,[[float(a),float(b)] for a,b in zip(LOW,HIGH)])),
            "optimizer_success":bool(fit.success),"optimizer_message":fit.message,"evaluations":fit.nfev,
            "fit_rmse_C":float(np.sqrt(np.mean(fit.fun**2))),"active_bounds":dict(zip(NAMES,map(int,fit.active_mask))),
            "scaled_jacobian_singular_values":sv.tolist(),"local_condition_number":float(sv[0]/sv[-1]) if sv[-1]>1e-12 else None,
            "assumptions":assumptions(),
            "limitations":"Retrospective model revision after inspecting all three curves; not blind validation. Erbs decomposition uses reported GHI; mirror gain is an upper-bound capture proxy, not a ray-traced measured orientation. Constant extra loss and pot share are effective coefficients. Evaporation approximation stops at 20% mass loss. Gap extrapolation remains. No uncertainty claims from local Jacobian."}
    for name,day,prep,role in (("loaded_fit",TRAIN,train,"calibration"),("unloaded_fit",NOLOAD,empty,"calibration"),("retrospective_test",TEST,prepare(TEST),"held_out")):
        result[name]=evaluate(day,prep,fit.x,role)
    return result
