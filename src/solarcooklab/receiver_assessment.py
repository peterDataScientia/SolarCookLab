"""Bounded inverse assessment of the finned receiver, not blind validation."""
from dataclasses import replace
import numpy as np
from scipy.optimize import least_squares
from .finned_receiver import ReceiverInputs,experiment,compare_resolution,resolution_cases,FIELDS
from .external_reference_data import CHARGE

NAMES=("optical_fraction","shared_side_top_U_W_m2K","absorber_contact_m2K_W")
# Scenario bounds, not measured physical properties or priors.
LOW=np.array([.05,.5,0.])
HIGH=np.array([.86*.90*.92,25.,.015])
START=np.array([.23,5.,.001])
def inputs(x,mesh_mm=5.):
    return ReceiverInputs(mesh_mm=mesh_mm,optical_fraction=float(x[0]),
        side_U_W_m2K=float(x[1]),top_U_W_m2K=float(x[1]),absorber_contact_m2K_W=float(x[2]))

def residuals(case,name):
    """Fixed-length residual vector; never extrapolate an incomplete trajectory."""
    a=np.asarray(CHARGE[name],float)
    s=case["series"];ts=np.asarray(s["time_s"]);end=ts[-1]
    times=a[1:,0]*60;valid=times<=end+1e-8
    # Large positive missing penalty, increasing with missing duration.
    missing=150.+100.*np.maximum(0.,times-end)/times[-1]
    errors=[]
    for j,field in enumerate(FIELDS,1):
        e=missing.copy()
        e[valid]=np.interp(times[valid],ts,s[field])-a[1:,j][valid]
        errors.extend(e)
    return np.array(errors)

def assess(max_nfev=24,include_resolution=True):
    """Fit only potatoes at 5 mm; unchanged parameters transferred to rice."""
    if not isinstance(max_nfev,int) or not 1<=max_nfev<=40: raise ValueError("max_nfev must be 1–40")
    # Normalize the three parameters before finite differences.
    scale=HIGH-LOW
    cache={}
    def objective(z):
        key=tuple(float(v) for v in z)
        if key not in cache:
            c=experiment("potatoes",inputs(LOW+scale*z))
            e=residuals(c,"potatoes")
            # Store only residuals and completeness, not all spatial results.
            cache[key]=(e,c["summary"]["termination"]=="schedule_end")
        return cache[key][0]
    z0=(START-LOW)/scale
    fit=least_squares(objective,z0,bounds=(0.,1.),diff_step=.025,max_nfev=max_nfev,
        ftol=1e-4,xtol=1e-4,gtol=1e-4)
    # Select optimizer endpoint unless a complete previously evaluated solution
    # has lower objective, or endpoint is incomplete and complete candidates exist.
    endpoint=tuple(float(v) for v in fit.x)
    objective(fit.x)
    complete=[k for k,(e,ok) in cache.items() if ok]
    best=min(complete,key=lambda k:float(cache[k][0]@cache[k][0])) if complete else endpoint
    chosen=best if not cache[endpoint][1] or (cache[best][0]@cache[best][0]<cache[endpoint][0]@cache[endpoint][0]) else endpoint
    x=LOW+scale*np.asarray(chosen);u=inputs(x)
    cases={"potatoes_calibration":experiment("potatoes",u),"rice_retrospective_transfer":experiment("rice",u)}
    for c in cases.values():
        c["coverage_fraction"]=float(sum(v["matched"] for v in c["metrics"].values())/sum(v["total"] for v in c["metrics"].values()))
    e=residuals(cases["potatoes_calibration"],"potatoes")
    singular=np.linalg.svd(fit.jac,compute_uv=False)
    return {"validated":False,"parameters":dict(zip(NAMES,map(float,x))),
        "bounds":{n:[float(lo),float(hi)] for n,lo,hi in zip(NAMES,LOW,HIGH)},
        "initial_parameters":dict(zip(NAMES,map(float,START))),
        "active_bounds":{n:"lower" if z<=.001 else "upper" if z>=.999 else "interior" for n,z in zip(NAMES,chosen)},
        "optimizer_success":bool(fit.success),"optimizer_message":str(fit.message),"optimizer_nfev":int(fit.nfev),
        "forward_evaluations":len(cache),"selected_optimizer_endpoint":chosen==endpoint,
        "complete_candidates":len(complete),"penalized_calibration_rmse_C":float(np.sqrt(np.mean(e*e))),
        "endpoint_scaled_jacobian_singular_values":singular.tolist(),
        "endpoint_local_condition_number":float(singular[0]/singular[-1]) if singular[-1]>1e-12 else None,
        "cases":cases,
        "convergence":compare_resolution(resolution_cases(u,cases["potatoes_calibration"])) if include_resolution else [],
        "limitations":"Potato-only bounded exploratory fit; rice already inspected, retrospective transfer not blind validation. Equal weight per sensor/time; missing predictions penalized, no extrapolation. Shared side/top U and absorber contact are effective parameters, not measured properties. Finite-difference Jacobian at optimizer endpoint is a local diagnostic only; no uncertainty inference. Probe coordinates and losses uncertain. Compare only common duration; no cooking prediction."}
