"""Bounded discrete discharge calibration and retrospective cross-experiment transfer.

No changes to the physical solver, charging coefficients or default discharge parameters.
"""
from dataclasses import replace
from itertools import product
from math import sqrt
import numpy as np
from .external_reference_data import COOK,SALT_SOURCE
from .finned_receiver import experiment
from .receiver_assessment import inputs
from .receiver_sensitivity import BASE
from .receiver_discharge import evaluate
from .receiver_discharge_assessment import records,FIELDS
from .receiver_identifiability import _jacobian,_summary

NAMES=("conductance_W_K","load_loss_W_K","receiver_loss_scale")
LOW=np.array([.75,.25,.5])
HIGH=np.array([4.5,.75,1.5])
CENTER=np.array([3.,.5,1.])
GRID_G=(.75,1.5,2.25,3.,4.5)
GRID_U=(.25,.5,.75)
STEPS=(.10,.05)
EXPERIMENTS=("potatoes","rice")


def expected_keys(name):
    """Predeclared observation support; imposed initial values never count."""
    return [(field,float(a[0])) for field in FIELDS for a in COOK[name]
            if a[0]>0 and (name!="potatoes" or a[0]<=11)
            and not (field=="load" and name=="rice" and a[0]==20)]


def residual_vector(case,name):
    rr={(r["field"],r["time_min"]):r for r in records(case) if r["comparable"]}
    keys=expected_keys(name)
    if case["summary"]["termination"]!="schedule_end" or set(rr)!=set(keys):
        return None
    # Equal aggregate squared weight for each measured channel; not uncertainty weighting.
    counts={f:sum(k[0]==f for k in keys) for f in FIELDS}
    return np.array([rr[k]["residual_C"]/sqrt(3*counts[k[0]]) for k in keys])


def score(case,name):
    v=residual_vector(case,name)
    return float(np.linalg.norm(v)) if v is not None else None


def select_grid(rows,criteria,*,tolerance=.05):
    """Deterministic minimum; report discrete near-optimal region, not confidence bounds."""
    valid=[r for r in rows if all(r.get(n) is not None for n in criteria)]
    if not valid:raise RuntimeError("No complete candidate for calibration")
    def objective(r):return sqrt(sum(r[n]**2 for n in criteria)/len(criteria))
    winner=min(valid,key=lambda r:(objective(r),r["conductance_W_K"],r["load_loss_W_K"]))
    best=objective(winner);near=[r for r in valid if objective(r)<=best*(1+tolerance)+1e-12]
    out={n:float(winner[n]) for n in NAMES}
    out.update(objective_C=best,near_optimal_count=len(near),valid_grid_count=len(valid),
        near_optimal_ranges={n:[min(r[n] for r in near),max(r[n] for r in near)] for n in NAMES[:2]},
        grid_edge={n:bool(winner[n] in (min(r[n] for r in rows),max(r[n] for r in rows))) for n in NAMES[:2]})
    return out


def characterize(*,grid_g=GRID_G,grid_u=GRID_U,include_fine=True,include_identifiability=True,charge_cache=None):
    gs=tuple(map(float,grid_g));us=tuple(map(float,grid_u))
    if not gs or not us or len(set(gs))!=len(gs) or len(set(us))!=len(us) or not all(LOW[0]<=g<=HIGH[0] for g in gs) or not all(LOW[1]<=u<=HIGH[1] for u in us):
        raise ValueError("Grid values must be unique and within predeclared bounds")
    if 3. not in gs or .5 not in us:raise ValueError("Grid must include nominal parameters")
    cases={};cache={};charges={};grid=[];svd={};jac_rows=[];transfer=[]
    def case(name,mm,mode,x):
        key=(name,mm,mode,tuple(map(float,x)))
        if key not in cache:
            u=replace(inputs(BASE),mesh_mm=mm,max_step_s=15.)
            charge=None
            if mode=="charge_restart":
                ck=(name,mm)
                if ck not in charges:
                    ch=charge_cache.get(ck) if charge_cache else None
                    charges[ck]=experiment(name,u) if ch is None else ch
                charge=charges[ck]
            r=evaluate(name,u,mode,charge=charge,discharge_options=dict(zip(NAMES,key[-1])))
            if r["summary"]["max_abs_energy_residual_J"]>.05:raise RuntimeError("Discharge energy ledger failed closure")
            cid=f"{name}__{mm:g}__{mode}__"+"__".join(f"{v:.12g}" for v in key[-1])
            cache[key]=(cid,r);cases[cid]=r
        return cache[key]
    for g,u in product(gs,us):
        x=(g,u,1.)
        row=dict(zip(NAMES,x))
        for n in EXPERIMENTS:
            cid,c=case(n,5.,"probe_initialized",x)
            row[n]=score(c,n);row[n+"_case_id"]=cid
        row["joint_C"]=sqrt(sum(row[n]**2 for n in EXPERIMENTS)/2) if all(row[n] is not None for n in EXPERIMENTS) else None
        grid.append(row)
    selected={"nominal":dict(zip(NAMES,CENTER.tolist())),
        "potatoes_fit":select_grid(grid,("potatoes",)),
        "rice_fit":select_grid(grid,("rice",)),
        "joint_fit":select_grid(grid,EXPERIMENTS)}
    if include_identifiability:
        mats={}
        for n in EXPERIMENTS:
            def vector(x):
                _,c=case(n,5.,"probe_initialized",x)
                e=residual_vector(c,n)
                if e is None:raise RuntimeError("Incomplete finite-difference trajectory")
                return e
            a,schemes=_jacobian(vector,CENTER,LOW,HIGH,STEPS[0])
            b,_=_jacobian(vector,CENTER,LOW,HIGH,STEPS[1]);mats[n]=(a,b)
            for k,aa,bb in zip(expected_keys(n),a,b):
                jac_rows.append(dict(experiment=n,field=k[0],time_min=k[1],
                    **{"coarse_"+p:float(v) for p,v in zip(NAMES,aa)},**{"fine_"+p:float(v) for p,v in zip(NAMES,bb)}))
        mats["joint"]=(np.vstack([mats[n][0] for n in EXPERIMENTS])/sqrt(2),
                       np.vstack([mats[n][1] for n in EXPERIMENTS])/sqrt(2))
        for n,(a,b) in mats.items():
            report=_summary(b,NAMES)
            report["coarse_singular_values_C"]=_summary(a,NAMES)["singular_values_C"]
            report["two_parameter_summary"]=_summary(b[:,:2],NAMES[:2])
            report["difference_schemes"]=dict(zip(NAMES,schemes))
            report["relative_column_step_disagreement"]={p:float(np.linalg.norm(a[:,i]-b[:,i])/max(np.linalg.norm(b[:,i]),1e-12)) for i,p in enumerate(NAMES)}
            svd[n]=report
    # 5 mm calibration and transfer, 2.5 mm no-refit repeat, plus charge-restart challenge.
    for mm,mode in ((5.,"probe_initialized"),(2.5,"probe_initialized"),(2.5,"charge_restart")) if include_fine else ((5.,"probe_initialized"),):
        for label,values in selected.items():
            x=tuple(values[p] for p in NAMES)
            for name in EXPERIMENTS:
                cid,c=case(name,mm,mode,x);v=score(c,name)
                refid,ref=case(name,mm,mode,CENTER);baseline=score(ref,name)
                role="baseline" if label=="nominal" else "joint_calibration" if label=="joint_fit" else "calibration" if label==name+"_fit" else "cross_experiment_transfer"
                transfer.append(dict(selection=label,experiment=name,role=role,mesh_mm=mm,mode=mode,case_id=cid,
                    **dict(zip(NAMES,x)),balanced_rmse_C=v,nominal_rmse_C=baseline,
                    delta_rmse_C=v-baseline if v is not None and baseline is not None else None,
                    full_coverage=v is not None,termination=c["summary"]["termination"],**c["metrics"]))
    return dict(source=SALT_SOURCE,validated=False,parameters_fitted=True,fit_type="discrete_grid_diagnostic",
        default_parameters_changed=False,parameter_order=list(NAMES),bounds={n:[float(a),float(b)] for n,a,b in zip(NAMES,LOW,HIGH)},
        nominal=dict(zip(NAMES,CENTER.tolist())),fractional_steps=list(STEPS),grid_rows=grid,selections=selected,
        identifiability=svd,jacobian_rows=jac_rows,transfer_rows=transfer,cases=cases,
        limitations="Retrospective conditional calibration on baseline geometry and probe-initialized discharge. Both experiments were inspected during prior model development; transfer is not independent blind validation. Equal channel-weighted RMSE; joint fit gives both experiments equal weight. Only G and load loss varied on deterministic finite grid; receiver scale fixed to 1 in fits, included as a third sensitivity direction only. Bounds are analyst-selected illustrative ranges, not measured material properties. 5% near-optimal grid set is descriptive, not confidence interval. SVD uses range-scaled, weighted residual derivatives at nominal, not at fitted points; 1% rank is heuristic, not statistical or global identifiability. No incomplete trajectories ranked or extrapolated. Fine mesh and charge restart use selected parameters unchanged, including initial-condition errors. Potatoes after 11 min excluded; rice replacement temperature imposed and excluded from load score. Different food/vessel contact conditions need not share coefficients. No default promotion, no food doneness, no full CFD.")
