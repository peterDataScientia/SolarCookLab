import sys,csv,math
from pathlib import Path
from datetime import datetime,timedelta
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"models/extended"))
from uncertainty_storage import simulate
from audit_iringa import audit
idx=int(sys.argv[1])
rows=audit(); lookup={datetime.fromisoformat(r["eat"]):r for r in rows}
with open(ROOT/"climate/results/annual/annual_master.csv") as f:
    base=[r for r in csv.DictReader(f) if int(r["candidate"])==idx]
assert len(base)==1825
# Select 12 dates nearest the observed transition, plus 3 climate quantiles.
ordered=sorted(base,key=lambda r:abs(float(r["discharge_start_C"])-135.3))
dates=ordered[:12]
clim={r["date_EAT"]:float(r["solar_kWh_m2"]) for r in csv.DictReader(open(ROOT/"climate/iringa/daily_summary.csv"))}
ranked=sorted(base,key=lambda r:clim[r["date"]])
dates=list({r["date"]:r for r in dates+[ranked[int(q*1824)] for q in (.1,.5,.9)]}.values())
def forcing(date,hour):
    start=datetime.fromisoformat(date)+timedelta(hours=hour)
    vals=[lookup[start+timedelta(hours=i)] for i in range(10)]
    return lambda t:(float(vals[min(9,max(0,int(t//3600)))]["ALLSKY_SFC_SW_DWN"]),float(vals[min(9,max(0,int(t//3600)))]["T2M"]))
out=[]
for b in dates:
    date=b["date"];w=forcing(date,7);a=forcing(date,17)
    cases=[("baseline",{}, "original"),("identity",{},"identity")]+[(f"{p}_{s}",{p:s},"original") for p in ("k","cp","rho") for s in (.9,1.1)]
    for label,scales,scenario in cases:
        z=simulate(b["sample"],scenario=scenario,m=float(b["mass_kg"]),area=float(b["area_m2"]),f=float(b["fday"]),n=640,weather_fn=w,initial_C=w(0)[1],night_water_C=a(0)[1],low_temperature_floor=0.,charge_at_end=True,boiling_C=95.,night_loss_W_K=1.,night_ambient_fn=lambda t:a(t)[1],remove_vessel=True,property_scales=scales)
        assert max(z["day_energy_residual_J"],z["night_energy_residual_J"])<10
        if label=="baseline":
            for k in ("day_min","night_min"):
                x,y=float(b[k]),z[k]
                assert (math.isinf(x) and math.isinf(y)) or abs(x-y)<.1,(date,k,x,y)
        z.update(candidate=idx,date=date,perturbation=label,day_boiled=math.isfinite(z["day_min"]),night_boiled=math.isfinite(z["night_min"]))
        out.append(z)
        print(z,flush=True)
with open(f"uncertainty_{idx}.csv","w",newline="") as f:
    wr=csv.DictWriter(f,fieldnames=list(out[0]));wr.writeheader();wr.writerows(out)
print("UNCERTAINTY PASS",idx,len(out))
