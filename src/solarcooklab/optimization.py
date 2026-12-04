"""Bounded, deterministic design searches using the existing optics and thermal model."""
from dataclasses import replace, asdict
from math import isfinite, radians, sin, cos
import numpy as np
from scipy.integrate import trapezoid
from .geometry import BoxDesign
from .radiation import SolarConditions, optical_power
from .thermal import simulate

VERSION = "0.1.0"


def solar_schedule(latitude, longitude, altitude_m, start, duration_s,
                   dni=None, dhi=None, step_s=300.):
    """Compute sun positions once for a whole design search."""
    import pandas as pd
    from pvlib.location import Location
    if not all(isfinite(v) for v in (latitude,longitude,altitude_m,duration_s,step_s)):
        raise ValueError("Site inputs must be finite")
    if not -90<=latitude<=90 or not -180<=longitude<=180:
        raise ValueError("Invalid site coordinates")
    if not 0<duration_s<=86400 or not 0<step_s<=3600 or duration_s/step_s>1440:
        raise ValueError("Invalid duration or sampling interval")
    stamp=pd.Timestamp(start)
    if stamp.tzinfo is None:
        raise ValueError("Timezone-aware start required")
    t=np.linspace(0,duration_s,int(np.ceil(duration_s/step_s))+1)
    dates=pd.DatetimeIndex(stamp+pd.to_timedelta(t,unit="s"))
    site=Location(latitude,longitude,tz="UTC",altitude=altitude_m)
    pos=site.get_solarposition(dates)
    if (dni is None)!=(dhi is None):
        raise ValueError("Supply both DNI and DHI or neither")
    if dni is None:
        clear=site.get_clearsky(dates,model="ineichen",solar_position=pos)
        dn,dh=clear.dni.to_numpy(),clear.dhi.to_numpy()
    else:
        dn,dh=np.full(len(t),dni),np.full(len(t),dhi)
    return t,[SolarConditions(float(e),float(a),float(d),float(h)) for e,a,d,h in
              zip(pos.apparent_elevation,pos.azimuth,dn,dh)]


def _profile(design, materials, suns, rear, samples, specular):
    return np.array([optical_power(design,replace(s,rear_azimuth_deg=rear),
                          materials,samples=samples,specular_fraction=specular)["total_aperture_W"]
                     for s in suns])


def optimize_reflector(design, materials, times_s, suns, baseline_rear,
                       specular_fraction=None, angle_step=5, azimuth_step=15,
                       coarse_samples=16, fine_samples=64, shortlist=8):
    """Maximize total incident aperture energy over a fixed-orientation interval.

    Coarse grid + local refinement around shortlisted candidates. Includes the
    baseline in final comparison; no claim of a global continuous optimum.
    """
    t=np.asarray(times_s,dtype=float)
    if t.ndim!=1 or len(t)!=len(suns) or not len(t) or not np.isfinite(t).all():
        raise ValueError("Times and sun conditions must be paired")
    if t[0]!=0 or np.any(np.diff(t)<=0):
        raise ValueError("Time starts at zero and increases")
    if not isinstance(angle_step,int) or not 1<=angle_step<=30 or not isinstance(azimuth_step,int) or not 5<=azimuth_step<=90:
        raise ValueError("Invalid angular grid")
    if not 8<=coarse_samples<=fine_samples<=128 or not 1<=shortlist<=16:
        raise ValueError("Invalid search resolution")
    if not isfinite(baseline_rear) or not 0<=baseline_rear<=360:
        raise ValueError("Invalid baseline orientation")
    angles=sorted(set([5,90,design.reflector_angle]+list(range(5,91,angle_step))))
    azimuths=sorted(set([baseline_rear%360]+list(range(0,360,azimuth_step))))
    if len(angles)*len(azimuths)*len(suns)>150000:
        raise ValueError("Search too large; increase angular or time step")
    baseline=(float(design.reflector_angle),float(baseline_rear%360))
    def evaluate(angle,rear,samples):
        candidate=replace(design,reflector_angle=angle)
        q=_profile(candidate,materials,suns,rear,samples,specular_fraction)
        score=float(trapezoid(q,t)) if len(t)>1 else float(q[0])
        return {"angle_deg":angle,"rear_azimuth_deg":rear,"score":score}
    coarse=[evaluate(a,r,coarse_samples) for a in angles for r in azimuths]
    coarse.sort(key=lambda x:-x["score"])
    # Refine nearby angles and azimuths, and evaluate the unchanged baseline.
    candidates={baseline}
    for row in coarse[:shortlist]:
        for da in (-angle_step/2,0,angle_step/2):
            for dr in (-azimuth_step/2,0,azimuth_step/2):
                candidates.add((float(np.clip(row["angle_deg"]+da,5,90)),
                                float((row["rear_azimuth_deg"]+dr)%360)))
    fine=[evaluate(a,r,fine_samples) for a,r in sorted(candidates)]
    fine.sort(key=lambda x:(-x["score"],(x["angle_deg"],x["rear_azimuth_deg"])!=baseline))
    base=next(x for x in fine if (x["angle_deg"],x["rear_azimuth_deg"])==baseline)
    best=fine[0]
    return {"version":VERSION,"objective":"incident_aperture_energy_J" if len(t)>1 else "incident_aperture_power_W",
            "baseline":base,"best":best,"improvement_percent":100*(best["score"]/base["score"]-1) if base["score"]>0 else None,
            "coarse_candidates":len(coarse),"refined_candidates":len(fine),"coarse_samples":coarse_samples,
            "fine_samples":fine_samples,"angle_step":angle_step,"azimuth_step":azimuth_step,
            "ranking":fine,"coarse_ranking":coarse,"validated":False}


def compare_glazing(design, materials, inputs, times_s, suns, rear,
                    specular_fraction=None, gaps_mm=(6,12,20,40), samples=64):
    """Compare glazing under identical optics orientation, weather, load and coefficients.

    Loaded runs: fastest threshold crossing, otherwise highest final water T.
    Empty runs: highest final absorber T at the common end time.
    """
    t=np.asarray(times_s,dtype=float)
    if len(t)<2 or len(t)!=len(suns):
        raise ValueError("Glazing comparison requires an interval")
    gaps=sorted(set(float(g) for g in gaps_mm))
    if len(gaps)>12 or any(not isfinite(g) or not 3<=g<=60 for g in gaps):
        raise ValueError("Choose at most 12 gaps within 3–60 mm")
    if design.glazing_layers==2:
        gaps=sorted(set(gaps+[design.glazing_gap_mm]))
    configs=[(1,design.glazing_gap_mm)]+[(2,g) for g in gaps]
    # Aperture optics are independent of glazing count/gap in the present ideal model.
    q=_profile(design,materials,suns,rear,samples,specular_fraction)
    rows=[]
    for layers,gap in configs:
        candidate=replace(design,glazing_layers=layers,glazing_gap_mm=gap)
        _,r=simulate(candidate,materials,inputs,t,q)
        final=r["final_temperature_C"]
        rows.append({"glazing_layers":layers,"air_gap_mm":gap if layers==2 else 0.,
                     "water_final_C":final.get("water"),"absorber_final_C":final["absorber"],
                     "boiling_reached":r["boiling_reached"],"boiling_time_s":r["boiling_time_s"],
                     "duration_s":r["duration_s"],"water_gain_J":r["water_sensible_gain_J"],
                     "energy_residual_J":r["max_abs_energy_residual_J"],
                     "gap_max_rayleigh":r["gap_diagnostics"]["max_signed_rayleigh"] if r["gap_diagnostics"] else None,
                     "gap_max_nusselt":r["gap_diagnostics"]["max_nusselt"] if r["gap_diagnostics"] else None,
                     "gap_aspect_ratio":r["gap_diagnostics"]["aspect_ratio"] if r["gap_diagnostics"] else None,
                     "gap_screening_flags":r["gap_diagnostics"]["screening_flags"] if r["gap_diagnostics"] else [],
                     "within_gap_screening":r["gap_diagnostics"]["within_screening_envelope"] if r["gap_diagnostics"] else True})
    if inputs.water_kg>0:
        rows.sort(key=lambda x:(0,x["boiling_time_s"]) if x["boiling_reached"] else (1,-x["water_final_C"]))
        objective="fastest boiling threshold; otherwise highest final water temperature"
    else:
        rows.sort(key=lambda x:-x["absorber_final_C"])
        objective="highest final absorber temperature"
    screened=[r for r in rows if r["within_gap_screening"]]
    return {"objective":objective,"best":rows[0],"best_within_gap_screening":screened[0] if screened else None,"ranking":rows,
            "gap_model":inputs.gap_model,
            "rear_azimuth_deg":rear,"angle_deg":design.reflector_angle,"validated":False}


def reflector_rays(design, sun, samples=7):
    """Representative geometric rays on the same ideal plane as optical_power.

    Returns ray start, mirror point and endpoint (local metres, aperture z=0).
    The sparse visualization is illustrative sampling, not an interception estimate.
    """
    if not isinstance(samples,int) or not 2<=samples<=20:
        raise ValueError("Visualization samples must be 2–20")
    l,w,t,rt=(design.length/1000,design.width/1000,design.insulation/1000,
              design.reflector_thickness/1000)
    theta=radians(design.reflector_angle)
    u=np.array([0.,cos(theta),sin(theta)])
    n=np.array([0.,-sin(theta),cos(theta)])
    hinge=np.array([0.,w/2+t+rt,0.])
    e=radians(sun.elevation_deg); a=radians(sun.azimuth_deg-sun.rear_azimuth_deg)
    s=np.array([cos(e)*sin(a),cos(e)*cos(a),sin(e)])
    dot=float(s@n)
    if sun.elevation_deg<=0 or dot<=0:
        return []
    ray=-s+2*dot*n
    scale=max(l,w)*.85
    rows=[]
    for x in (np.arange(samples)+.5)*(l+2*t)/samples-(l+2*t)/2:
        for v in (np.arange(samples)+.5)*w/samples:
            p=hinge+v*u; p[0]=x
            distance=-p[2]/ray[2] if ray[2]<-1e-10 else np.inf
            hit=p+distance*ray if isfinite(distance) else None
            accepted=bool(hit is not None and abs(hit[0])<=l/2 and abs(hit[1])<=w/2)
            end=hit if hit is not None and distance<=3*scale else p+ray*scale
            rows.append({"start":(p+s*scale).tolist(),"mirror":p.tolist(),
                         "end":end.tolist(),"intercepts_aperture":accepted})
    return rows


def ray_figure(design,sun):
    import plotly.graph_objects as go
    l,w,t,rt=(design.length/1000,design.width/1000,design.insulation/1000,
              design.reflector_thickness/1000)
    theta=radians(design.reflector_angle)
    fig=go.Figure()
    def surface(name,points,color,opacity):
        x,y,z=zip(*points)
        fig.add_trace(go.Mesh3d(x=x,y=y,z=z,i=[0,0],j=[1,2],k=[2,3],
                               color=color,opacity=opacity,name=name,showlegend=True))
    surface("Aperture",[(-l/2,-w/2,0),(l/2,-w/2,0),(l/2,w/2,0),(-l/2,w/2,0)],"#38bdf8",.55)
    y=w/2+t+rt; h=(l+2*t)/2
    surface("Reflector",[(-h,y,0),(h,y,0),(h,y+w*cos(theta),w*sin(theta)),(-h,y+w*cos(theta),w*sin(theta))],"#94a3b8",.7)
    rays=reflector_rays(design,sun)
    for name,color,mode in [("Incident","#eab308","incident"),("Intercepted","#16a34a","hit"),("Missed","#dc2626","miss")]:
        points=[]
        for r in rays:
            if mode=="incident": points.extend([r["start"],r["mirror"],[None]*3])
            elif (mode=="hit")==r["intercepts_aperture"]: points.extend([r["mirror"],r["end"],[None]*3])
        if points:
            x,y,z=zip(*points)
            fig.add_trace(go.Scatter3d(x=x,y=y,z=z,mode="lines",line={"color":color,"width":3},name=name))
    fig.update_layout(template="none",paper_bgcolor="white",plot_bgcolor="white",font=dict(color="#243447",family="DejaVu Sans",size=14),height=540,margin=dict(l=0,r=0,b=35,t=0),scene=dict(bgcolor="white",aspectmode="data",camera=dict(eye=dict(x=1.05,y=-1.35,z=1.05),projection=dict(type="orthographic")),
                      xaxis_title="Local x (m)",yaxis_title="Rear y (m)",zaxis_title="Height above aperture (m)"))
    return fig
