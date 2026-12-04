"""Measured/predicted curve comparison and cooking-power screening.

ASAE S580.1 NOV2013 equations 1–4. Screening only, not certification.
Never infer beam-normal-plane insolation from aperture power.
"""
import csv,io
from math import isfinite
from datetime import date
import numpy as np
from scipy.stats import linregress,t as student_t

CP_WATER=4186.
STANDARD="ASAE S580.1 NOV2013 (R2022)"
SOURCE="https://www.she-inc.org/wp-content/uploads/2018/05/ASAE_S580.1.pdf"
def read_csv(raw,fields):
    if isinstance(raw,bytes): raw=raw.decode("utf-8-sig")
    reader=csv.DictReader(io.StringIO(raw))
    if not reader.fieldnames or len(reader.fieldnames)!=len(fields) or set(reader.fieldnames)!=set(fields):
        raise ValueError("CSV columns required: "+",".join(fields))
    rows=[]
    for row in reader:
        if None in row or any(row[k] is None for k in fields): raise ValueError("Malformed CSV row")
        rows.append({k:row[k].strip() if k=="date" else float(row[k]) for k in fields})
        if len(rows)>50000: raise ValueError("CSV row limit exceeded")
    if not rows: raise ValueError("Empty CSV")
    return rows

def _series(time,values):
    t=np.asarray(time,dtype=float);v=np.asarray(values,dtype=float)
    if t.ndim!=1 or v.shape!=t.shape or len(t)<2 or not np.isfinite(t).all() or not np.isfinite(v).all() or np.any(np.diff(t)<=0) or t[0]<0:
        raise ValueError("Time and values must be finite paired arrays with increasing nonnegative time")
    return t,v

def compare_curves(measured_time_s,measured_C,predicted_time_s,predicted_C,*,source,case_role="unclassified"):
    """Interpolate predictions only inside their time support, at observation times."""
    if not isinstance(source,str) or not source.strip(): raise ValueError("Measurement provenance required")
    if case_role not in ("calibration","held_out","unclassified"): raise ValueError("Unknown case role")
    t,y=_series(measured_time_s,measured_C);s,p=_series(predicted_time_s,predicted_C)
    mask=(t>=s[0])&(t<=s[-1])
    if mask.sum()<2: raise ValueError("Need two overlapping observations")
    obs=y[mask];pred=np.interp(t[mask],s,p);err=pred-obs
    den=float(np.sum((obs-obs.mean())**2))
    return {"source":source,"case_role":case_role,"validated":False,"observations":len(t),"matched":int(mask.sum()),
            "coverage_fraction":float(mask.mean()),"rmse_C":float(np.sqrt(np.mean(err**2))),"mae_C":float(np.mean(abs(err))),
            "bias_C":float(err.mean()),"max_abs_error_C":float(max(abs(err))),
            "r2":float(1-np.sum(err**2)/den) if den>0 else None,
            "rows":[{"time_s":float(a),"measured_C":float(b),"predicted_C":float(c),"residual_C":float(e)} for a,b,c,e in zip(t[mask],obs,pred,err)],
            "outside_prediction_support":t[~mask].tolist()}

def water_delivery(time_s,water_C,mass_kg):
    """Signed water sensible power over successive output intervals (any duration)."""
    t,y=_series(time_s,water_C)
    if not isfinite(mass_kg) or mass_kg<=0: raise ValueError("Positive water mass required")
    e=mass_kg*CP_WATER*np.diff(y);dt=np.diff(t)
    return {"duration_s":float(t[-1]-t[0]),"net_water_energy_J":float(sum(e)),
            "mean_signed_power_W":float(sum(e)/(t[-1]-t[0])),
            "intervals":[{"start_s":float(a),"end_s":float(b),"signed_water_power_W":float(p)} for a,b,p in zip(t[:-1],t[1:],e/dt)]}

SAMPLE_FIELDS=("date","solar_time_s","water_C","ambient_C","insolation_W_m2","wind_m_s")

def cooking_power(samples,mass_kg,intercept_area_m2,local_boiling_C,*,source,insolation_plane_confirmed=False,data_kind="measured"):
    """Screen 600-s nonoverlapping intervals; numerical criteria, not protocol certification.

    Sample timestamps are seconds after local solar midnight, not clock time.
    Time-weighted trapezoidal averages of piecewise-linear observations.
    Conservative daily exclusion if any sampled wind >2.5 m/s (duration unknown).
    """
    if not source.strip() or data_kind not in ("measured","synthetic","simulated"): raise ValueError("Source and data kind required")
    if not all(isfinite(v) and v>0 for v in (mass_kg,intercept_area_m2,local_boiling_C)) or not 50<=local_boiling_C<=110:
        raise ValueError("Invalid water load, intercept area or boiling temperature")
    if not insolation_plane_confirmed: raise ValueError("Confirm insolation is measured/modelled in the beam-normal reference plane, not GHI or aperture W")
    grouped={}
    for row in samples:
        day=date.fromisoformat(row["date"]).isoformat()
        grouped.setdefault(day,[]).append(row)
    if not grouped: raise ValueError("No sample days")
    intervals=[];day_flags={}
    def integrate(x,y):
        return float(np.sum(np.diff(x)*(y[:-1]+y[1:])/2))
    for day,rows in sorted(grouped.items()):
        rows=sorted(rows,key=lambda x:x["solar_time_s"])
        tt,water=_series([x["solar_time_s"] for x in rows],[x["water_C"] for x in rows])
        if tt[-1]>86400 or np.any(np.diff(tt)>600): raise ValueError("Solar timestamps within one day and sample gaps <=600 s required")
        _,amb=_series(tt,[x["ambient_C"] for x in rows])
        _,irr=_series(tt,[x["insolation_W_m2"] for x in rows])
        _,wind=_series(tt,[x["wind_m_s"] for x in rows])
        if np.any(wind<0) or np.any(irr<0): raise ValueError("Negative wind or insolation")
        flags=[]
        if integrate(tt,wind)/(tt[-1]-tt[0])>=1: flags.append("daily mean wind >=1 m/s")
        if np.max(wind)>2.5: flags.append("sampled wind >2.5 m/s; duration unresolved (conservative screen)")
        if np.min(irr)<450 or np.max(irr)>1100: flags.append("daily insolation outside 450–1100 W/m²")
        day_flags[day]=flags
        for start in np.arange(tt[0],tt[-1]-600+1e-7,600):
            end=start+600
            grid=np.r_[start,tt[(tt>start)&(tt<end)],end]
            w,a,g,v=[np.interp(grid,tt,z) for z in (water,amb,irr,wind)]
            avg=lambda z:integrate(grid,z)/600
            dt=avg(w-a);p=mass_kg*CP_WATER*(w[-1]-w[0])/600;I=avg(g)
            reasons=list(flags)
            if start<36000 or end>50400: reasons.append("outside 10–14 solar-time window")
            if min(a)<20 or max(a)>35: reasons.append("ambient outside 20–35 C")
            if min(w-a)<5 or max(w)>local_boiling_C-5: reasons.append("water outside test temperature window")
            if np.ptp(g)>100: reasons.append("sampled insolation variation >100 W/m²")
            intervals.append({"date":day,"start_s":float(start),"end_s":float(end),"delta_T_C":dt,"mean_insolation_W_m2":I,
                "power_W":float(p),"standardized_power_W":float(p*700/I) if I>0 else None,"screened":not reasons,"flags":reasons})
    valid=[x for x in intervals if x["screened"]]
    days=len(set(x["date"] for x in valid));flags=[]
    if abs(mass_kg/intercept_area_m2-7)>0.007: flags.append("water load differs from 7 kg/m² intercept area (0.1% numerical tolerance)")
    if len(valid)<30 or days<3: flags.append("fewer than 30 screened intervals or three days")
    if data_kind!="measured": flags.append("not measured data")
    fit=None
    if len(valid)>=3:
        x=np.array([a["delta_T_C"] for a in valid]);y=np.array([a["standardized_power_W"] for a in valid])
        if np.ptp(x)>0 and np.ptp(y)>0:
            fit=fit_standardized_power(x,y)
            if fit["r2"]<=.75: flags.append("regression R² <=0.75")
            if not min(x)<=50<=max(x): flags.append("50 C temperature difference outside observed range")
    if fit is None: flags.append("insufficient nonconstant observations for fit")
    return {"standard":STANDARD,"standard_source":SOURCE,"source":source,"data_kind":data_kind,
            "screened_count":len(valid),"screened_days":days,"interval_count":len(intervals),
            "numerical_screen_pass":not flags,"certified":False,"flags":flags,"day_flags":day_flags,"fit":fit,"intervals":intervals,
            "limitations":"Sampled weather only; apparatus, tracking, measurement uncertainty, shielding and full protocol compliance require independent review."}


def fit_standardized_power(delta_T_C,power_W):
    """OLS for already standardized power observations; no protocol certification."""
    x=np.asarray(delta_T_C,dtype=float);y=np.asarray(power_W,dtype=float)
    if x.ndim!=1 or x.shape!=y.shape or len(x)<3 or not np.isfinite(x).all() or not np.isfinite(y).all() or np.ptp(x)==0 or np.ptp(y)==0:
        raise ValueError("At least three finite, nonconstant paired observations required")
    reg=linregress(x,y)
    val=float(reg.intercept+50*reg.slope)
    ss=float(np.sum((x-x.mean())**2))
    se=reg.stderr*np.sqrt(ss)
    ci=float(student_t.ppf(.975,len(x)-2)*se*np.sqrt(1/len(x)+(50-x.mean())**2/ss))
    return {"intercept_W":float(reg.intercept),"slope_W_K":float(reg.slope),"r2":float(reg.rvalue**2),
            "power_at_50_W":val,"mean_fit_95ci_halfwidth_W":ci,"delta_T_range_C":[float(min(x)),float(max(x))]}
