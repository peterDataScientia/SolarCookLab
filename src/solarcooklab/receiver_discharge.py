"""Conservative receiver discharge with a separate lumped load and batch events.

Temperature-based PCM solidification is a proxy, not a measured solid fraction.
The load is not a resolved food, oil or steam flow model.
"""
from dataclasses import dataclass, asdict, replace
from math import pi, isfinite
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import bmat, csr_matrix, diags, coo_matrix
from .finned_receiver import mesh, _salt_T, _vertical_extra, _conductivity_correction, ReceiverInputs, experiment
from .external_reference import salt_enthalpy_kJ_kg
from .external_reference_data import COOK, SALT_SOURCE
from .receiver_assessment import inputs
from .receiver_sensitivity import BASE
from .receiver_geometry import CONTACTS
from .receiver_forward import SHORTLIST
from .receiver_design import DESIGNS

@dataclass(frozen=True)
class Load:
    capacity_J_K: float
    water_kg: float = 0.
    boiling_C: float = 100.
    def __post_init__(self):
        if not all(isfinite(x) for x in (self.capacity_J_K,self.water_kg,self.boiling_C)) or self.capacity_J_K<=0 or self.water_kg<0 or not 50<=self.boiling_C<=110:
            raise ValueError("Invalid load properties")
        if self.capacity_J_K<=4187*self.water_kg and self.water_kg>0:
            raise ValueError("Wet load must include non-water thermal capacity")
    def temperature(self,h):
        if not self.water_kg: return h/self.capacity_J_K
        hb=self.capacity_J_K*self.boiling_C
        if h<=hb: return h/self.capacity_J_K
        # Once the latent inventory is exhausted, terminate rather than predict dry cooking.
        return self.boiling_C
    def latent_equivalent_kg(self,h):
        if not self.water_kg: return 0.
        return float(np.clip((h-self.capacity_J_K*self.boiling_C)/2257000,0,self.water_kg))

OIL=Load(.250*.915*2198)
POTATO=Load(OIL.capacity_J_K+.180*3670)
RICE=Load((.125+.200)*4187,.200)
ASSUMPTIONS={
    "nominal":(3.,.5),
    "weak_contact":(1.5,.5),
    "high_loss":(3.,1.),
}

def initial_from_probes(u,lower,upper,absorber=None):
    m=mesh(u);profile=np.interp(m["zc"],[.01,.06],[lower,upper])
    T=np.empty(m["n"]);T[:m["pcm_idx"].size]=np.repeat(profile,len(m["xc"]))
    j,l=np.where(m["fin_idx"]>=0);T[m["fin_idx"][j,l]]=profile[j]
    T[m["bottom"]]=lower if absorber is None else absorber;T[m["top"]]=upper
    return T

def initial_from_charge(u,charge):
    if charge["inputs"]!=asdict(u) or charge["summary"]["boundary_mode"]!="solar_forward" or charge["summary"]["termination"]!="schedule_end":
        raise ValueError("Restart requires completed solar-forward charge on identical geometry and parameters")
    m=mesh(u);g=charge["mesh"];s=charge["series"];mask=m["fin_idx"]>=0
    if not np.array_equal(g["x_edges_m"],m["xe"]) or not np.array_equal(g["z_edges_m"],m["ze"]) or not np.array_equal(g["fin_mask"],mask):
        raise ValueError("Restart mesh mismatch")
    T=np.empty(m["n"]);T[:m["pcm_idx"].size]=np.asarray(g["final_pcm_C"]).ravel()
    T[m["fin_idx"][mask]]=np.asarray(g["final_fin_C"])[mask]
    T[m["bottom"]]=s["absorber_C"][-1];T[m["top"]]=s["pot_C"][-1]
    return T

def simulate(u,initial,load,load_C,duration_s,*,events=(),ambient_C=30.,conductance_W_K=3.,load_loss_W_K=.5,bottom_U_W_m2K=2.,receiver_loss_scale=1.,sample_s=30.):
    """Events: (seconds, 'replace' or 'add', new Load, incoming Celsius).
    Add preserves existing load enthalpy; replace removes all old load enthalpy.
    Zero solar input; insulated bottom loss replaces exposed charging radiation.
    """
    m=mesh(u);n=m["n"];p=m["pcm_idx"].size;mass=m["mass"];cp=m["cp"]
    T=np.asarray(initial,float);events=tuple(events)
    if T.shape!=(n,) or not np.isfinite(T).all() or np.any(T>=u.limit_C) or np.any(T<-40):
        raise ValueError("Invalid initial receiver state")
    if not all(isfinite(v) for v in (load_C,duration_s,ambient_C,conductance_W_K,load_loss_W_K,bottom_U_W_m2K,receiver_loss_scale,sample_s)) or not 0<duration_s<=86400 or not 0<sample_s<=duration_s or not -40<=ambient_C<=80 or not -40<=load_C<u.limit_C or (load.water_kg and load_C>load.boiling_C) or min(conductance_W_K,load_loss_W_K,bottom_U_W_m2K,receiver_loss_scale)<0:
        raise ValueError("Invalid discharge conditions")
    times=[0.,*[e[0] for e in events],duration_s]
    if not np.isfinite(times).all() or np.any(np.diff(times)<=0):raise ValueError("Events must be strictly inside the schedule")
    E=T*mass*cp;E[:p]=1000*mass[:p]*salt_enthalpy_kJ_kg(T[:p])
    # Ledger: heat to load, bottom, side, top, load ambient, incoming, removed.
    y=np.r_[E,load.capacity_J_K*load_C,np.zeros(7)];orig=y.copy()
    bottom,top=m["bottom"],m["top"];A=pi*.08**2
    loss=u.side_U_W_m2K*m["side"];loss[bottom]+=bottom_U_W_m2K*A;loss[top]+=u.top_U_W_m2K*A;loss*=receiver_loss_scale
    va,vb,vg=m["vertical"].T;va=va.astype(int);vb=vb.astype(int)
    ca,cb,*cr=m["conductive"].T;ca=ca.astype(int);cb=cb.astype(int)
    hk=salt_enthalpy_kJ_kg(np.array([110.,120.,210.,220.]))
    cps=1000*np.array([.75,4.1,1.4,12.,1.6])
    def decode(y):
        return np.r_[_salt_T(y[:p]/(1000*mass[:p])),y[p:n]/(mass[p:]*cp[p:])]
    def rhs(sec,y):
        t=decode(y);tl=load.temperature(y[n]);q=conductance_W_K*(t[top]-tl)
        heat=m["L"]@t-loss*(t-ambient_C);heat[top]-=q
        if u.liquid_vertical_multiplier>1:
            extra,*_=_vertical_extra(t[va],t[vb],vg,u.liquid_vertical_multiplier)
            np.add.at(heat,va,-extra);np.add.at(heat,vb,extra)
        if u.liquid_conductivity_ratio!=1:
            extra,*_=_conductivity_correction(t[ca],t[cb],*cr,u.liquid_conductivity_ratio)
            np.add.at(heat,ca,-extra);np.add.at(heat,cb,extra)
        ll=load_loss_W_K*(tl-ambient_C)
        return np.r_[heat,q-ll,q,loss[bottom]*(t[bottom]-ambient_C),receiver_loss_scale*u.side_U_W_m2K*(m["side"]@(t-ambient_C)),loss[top]*(t[top]-ambient_C),ll,0.,0.]
    def jac(sec,y):
        t=decode(y);inv=np.r_[1/(mass[:p]*cps[np.searchsorted(hk,y[:p]/(1000*mass[:p]),side="right")]),1/(mass[p:]*cp[p:])]
        il=0. if load.water_kg and y[n]>=load.capacity_J_K*load.boiling_C else 1/load.capacity_J_K
        j=m["L"]-diags(loss+np.eye(1,n,top).ravel()*conductance_W_K)
        if u.liquid_vertical_multiplier>1:
            _,a,b=_vertical_extra(t[va],t[vb],vg,u.liquid_vertical_multiplier)
            j+=coo_matrix((np.r_[-a,-b,a,b],(np.r_[va,va,vb,vb],np.r_[va,vb,va,vb])),shape=(n,n)).tocsr()
        if u.liquid_conductivity_ratio!=1:
            _,a,b=_conductivity_correction(t[ca],t[cb],*cr,u.liquid_conductivity_ratio)
            j+=coo_matrix((np.r_[-a,-b,a,b],(np.r_[ca,ca,cb,cb],np.r_[ca,cb,ca,cb])),shape=(n,n)).tocsr()
        v=np.zeros(n);v[top]=conductance_W_K
        J=bmat([[j@diags(inv),csr_matrix((v*il)[:,None])],[csr_matrix((v*inv)[None,:]),csr_matrix([[-(conductance_W_K+load_loss_W_K)*il]])]],format="csr")
        ledger=np.zeros((7,n+1));ledger[0,:n]=v*inv;ledger[0,n]=-conductance_W_K*il
        ledger[1,bottom]=loss[bottom]*inv[bottom];ledger[2,:n]=receiver_loss_scale*u.side_U_W_m2K*m["side"]*inv
        ledger[3,top]=loss[top]*inv[top];ledger[4,n]=load_loss_W_K*il
        return bmat([[J,csr_matrix((n+1,7))],[csr_matrix(ledger),csr_matrix((7,7))]],format="csc")
    def dry(sec,y):return load.capacity_J_K*load.boiling_C+load.water_kg*2257000-y[n] if load.water_kg else 1.
    dry.terminal=True;dry.direction=-1
    def cutoff(sec,y):return u.limit_C-max(np.max(decode(y)),load.temperature(y[n]))
    cutoff.terminal=True;cutoff.direction=-1
    rows=[];event_rows=[];termination="schedule_end"
    # Probe interpolation identical to charging (central pure PCM strip).
    x,z=m["xc"],m["zc"];eligible=np.flatnonzero((x>u.fin_thickness_mm/2000)&(x<u.fin_spacing_mm/1000-u.fin_thickness_mm/2000))
    if not len(eligible):eligible=np.flatnonzero(~np.any(m["fin_idx"]>=0,axis=0))
    if not len(eligible):raise ValueError("No probe interpolation support")
    def record(sec,y,batch):
        tt=decode(y);pcm=tt[:p].reshape(len(z),len(x));line=np.array([np.interp(u.probe_x_mm/1000,x[eligible],r[eligible]) for r in pcm])
        led=y[n+1:];delta=y[:n+1].sum()-orig[:n+1].sum()
        return dict(time_s=float(sec),batch=batch,lower_pcm_C=float(np.interp(.01,z,line)),upper_pcm_C=float(np.interp(.06,z,line)),
            absorber_C=float(tt[bottom]),vessel_C=float(tt[top]),load_C=float(load.temperature(y[n])),
            solidification_proxy=float(np.clip((220.-tt[:p])/10.,0,1)@mass[:p]/u.pcm_mass_kg),
            pcm_released_J=float(orig[:p].sum()-y[:p].sum()),heat_to_load_J=float(led[0]),
            receiver_loss_J=float(sum(led[1:4])),load_loss_J=float(led[4]),incoming_J=float(led[5]),removed_J=float(led[6]),
            load_latent_equivalent_kg=load.latent_equivalent_kg(y[n]),energy_residual_J=float(delta+sum(led[1:5])-led[5]+led[6]),
            receiver_residual_J=float(y[:n].sum()-orig[:n].sum()+sum(led[:4])),
            load_residual_J=float(y[n]-orig[n]-led[0]+led[4]-led[5]+led[6]))
    for i,(start,end) in enumerate(zip(times,times[1:])):
        sol=solve_ivp(rhs,(start,end),y,method="BDF",jac=jac,dense_output=True,rtol=2e-6,atol=.002,max_step=u.max_step_s,events=(dry,cutoff))
        if not sol.success:raise RuntimeError(sol.message)
        finish=float(sol.t[-1]);grid=np.unique(np.r_[np.arange(start,finish,sample_s),finish]);Y=sol.sol(grid)
        if not np.isfinite(Y).all():raise RuntimeError("Nonfinite discharge")
        rows.extend(record(t,v,i+1) for t,v in zip(grid,Y.T))
        y=sol.y[:,-1].copy()
        if sol.t_events[0].size or sol.t_events[1].size:
            termination="water_inventory_exhausted" if sol.t_events[0].size else "temperature_limit";break
        if i<len(events):
            _,kind,new,incoming_C=events[i]
            if not isfinite(incoming_C) or not -40<=incoming_C<u.limit_C or (new.water_kg and incoming_C>new.boiling_C):raise ValueError("Invalid incoming temperature")
            before=y[n]
            if kind=="replace":
                added=new.capacity_J_K*incoming_C;removed=before;y[n]=added
            elif kind=="add" and not load.water_kg and not new.water_kg and new.capacity_J_K>load.capacity_J_K:
                added=(new.capacity_J_K-load.capacity_J_K)*incoming_C;removed=0.;y[n]+=added
            else:raise ValueError("Invalid event or additive wet load")
            y[n+6]+=added;y[n+7]+=removed
            event_rows.append(dict(time_s=end,kind=kind,before_C=load.temperature(before),after_C=new.temperature(y[n]),added_J=added,removed_J=removed))
            load=new
    last=rows[-1]
    return {"rows":rows,"events":event_rows,"summary":{**last,"termination":termination,
        "duration_s":last["time_s"],"max_abs_energy_residual_J":max(abs(r[k]) for r in rows for k in ("energy_residual_J","receiver_residual_J","load_residual_J"))},
        "validated":False}

def protocol(name,ambient_C=30.):
    if name=="potatoes":return OIL,((660.,"add",POTATO,ambient_C),),1020.,170.
    if name=="rice":return RICE,((1200.,"replace",RICE,30.4),),2400.,98.
    raise ValueError("Unknown cooking experiment")

def evaluate(name,u,mode,scenario="nominal",charge=None,*,discharge_options=None):
    a=np.asarray(COOK[name]);load,events,duration,target=protocol(name)
    G,U=ASSUMPTIONS[scenario]
    options=dict(conductance_W_K=G,load_loss_W_K=U,ambient_C=30.,bottom_U_W_m2K=2.,receiver_loss_scale=1.)
    if discharge_options is not None:
        if not set(discharge_options)<=set(options):raise ValueError("Unknown discharge option")
        options.update(discharge_options)
    if mode=="probe_initialized":T=initial_from_probes(u,*a[0,1:3])
    elif mode=="charge_restart":
        charge=experiment(name,u) if charge is None else charge
        T=initial_from_charge(u,charge)
    else:raise ValueError("Unknown initialization mode")
    r=simulate(u,T,load,a[0,3],duration,events=events,**options)
    rows=r["rows"];matched=[]
    for t,low,high,temp in a:
        # Rice 20 min observation is post-replacement; potato 11 min is pre-addition.
        same=[v for v in rows if abs(v["time_s"]-t*60)<1e-7]
        if not same:continue
        v=same[0] if name=="potatoes" and t==11 else same[-1]
        matched.append(dict(time_min=float(t),batch=v["batch"],lower_measured_C=float(low),upper_measured_C=float(high),load_measured_C=float(temp),
            lower_predicted_C=v["lower_pcm_C"],upper_predicted_C=v["upper_pcm_C"],load_predicted_C=v["load_C"],
            protocol_comparable=bool(name!="potatoes" or t<=11),initial_observation=bool(t==0),load_initial_condition=bool(t==0 or (name=="rice" and t==20))))
    limits=[]
    for batch in (1,2):
        rr=[v for v in rows if v["batch"]==batch]
        if not rr:continue
        crossing=next((v["time_s"]-rr[0]["time_s"] for v in rr if v["load_C"]>=target),None)
        limits.append(dict(batch=batch,target_C=target,first_sample_at_target_s=crossing))
    metrics={}
    for field in ("lower","upper","load"):
        err=[v[field+"_predicted_C"]-v[field+"_measured_C"] for v in matched if not v["initial_observation"] and v["protocol_comparable"] and not (field=="load" and v["load_initial_condition"])]
        metrics[field+"_rmse_C"]=float(np.sqrt(np.mean(np.square(err)))) if err else None
        metrics[field+"_matched_count"]=len(err)
    m=mesh(u);p=m["pcm_idx"].size
    r.update(name=name,mode=mode,scenario=scenario,inputs=asdict(u),matched=matched,thresholds=limits,metrics=metrics,
        assumed_load_conductance_W_K=options["conductance_W_K"],assumed_load_loss_W_K=options["load_loss_W_K"],discharge_options=options,
        initial_receiver_energy_J=float(np.dot(T*m["mass"],m["cp"])+1000*np.dot(m["mass"][:p],salt_enthalpy_kJ_kg(T[:p]))))
    return r

def audit(names=("potatoes","rice"),designs=("baseline","B"),contacts=tuple(CONTACTS)):
    cases={};summary=[]
    for name in names:
        for label in designs:
            for contact in contacts:
                af,fr=CONTACTS[contact];base=inputs(BASE)
                u=replace(base,mesh_mm=2.5,max_step_s=15.,absorber_contact_m2K_W=base.absorber_contact_m2K_W*af,fin_contact_m2K_W=fr,**DESIGNS[SHORTLIST[label]])
                charge=experiment(name,u)
                for mode,scenario in [("charge_restart","nominal")]+([("probe_initialized",s) for s in ASSUMPTIONS] if label=="baseline" else []):
                    r=evaluate(name,u,mode,scenario,charge)
                    if r["summary"]["max_abs_energy_residual_J"]>.05:raise RuntimeError("Discharge energy ledger failed closure")
                    key="__".join((name,label,contact,mode,scenario));cases[key]=r
                    summary.append(dict(experiment=name,design=label,contact=contact,mode=mode,scenario=scenario,**r["summary"],**r["metrics"],
                        batch1_threshold_s=r["thresholds"][0]["first_sample_at_target_s"],
                        batch2_threshold_s=r["thresholds"][1]["first_sample_at_target_s"] if len(r["thresholds"])>1 else None))
    paired=[]
    for name in names:
        for contact in contacts:
            ref=cases.get("__".join((name,"baseline",contact,"charge_restart","nominal")))
            for label in designs:
                if label=="baseline" or ref is None:continue
                candidate=cases["__".join((name,label,contact,"charge_restart","nominal"))]
                a,b=ref["summary"],candidate["summary"]
                comparable=a["duration_s"]==b["duration_s"] and a["termination"]==b["termination"]=="schedule_end"
                paired.append(dict(experiment=name,contact=contact,design=label,comparable=comparable,
                    heat_to_load_delta_kJ=(b["heat_to_load_J"]-a["heat_to_load_J"])/1000 if comparable else None,
                    pcm_released_delta_kJ=(b["pcm_released_J"]-a["pcm_released_J"])/1000 if comparable else None))
    return dict(cases=cases,summary_rows=summary,paired_rows=paired,source=SALT_SOURCE,validated=False,parameters_fitted=False,
        limitations="Zero solar indoor discharge; assumed 30 °C ambient, effective insulated bottom U=2 W/m²K, load conductance and loss not measured or fitted. Probe initialization reconstructs PCM and assumes metal temperature; charge restart preserves every spatial node, but neglects transfer time indoors. Oil 250 mL, density assumed 0.915 kg/L (paper unit typo), cp 2198 J/kgK; at 11 min add 180 g potatoes at assumed 30 °C, cp 3670; subsequent additions/removals unknown and not modeled, post-11-min comparison excluded from RMSE. Rice 125 g plus 200 mL water, cp 4187; 100 °C boiling plateau with finite latent inventory, reversible apparent latent inventory (reported as equivalent kg, not tracked evaporated mass; no absorption or steam transport); replace batch at 20 min using measured 30.4 °C initial load. No prediction of food doneness; threshold is first sampled temperature, not cooking completion. PCM solidification proxy is not measured fraction. Reference comparison is diagnostic, not independent validation.")
