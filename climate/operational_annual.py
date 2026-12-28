"""Independent daily operational reliability, one candidate/year per job."""
import sys,csv,math,json
from pathlib import Path
from datetime import datetime,timedelta
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"models/extended"))
from operational_storage import simulate
from audit_iringa import audit
rows=audit()
lookup={datetime.fromisoformat(r["eat"]):r for r in rows}
with (ROOT/"climate/results/iringa_robust_pareto_full.csv").open() as f:
    candidates=[r for r in csv.DictReader(f) if r["robust_pareto"]=="true"]
assert len(candidates)==10
idx,year=map(int,sys.argv[1:]); c=candidates[idx]
with (ROOT/"climate/iringa/daily_summary.csv").open() as f:
    dates=[r["date_EAT"] for r in csv.DictReader(f)]
def forcing(date,hour):
    start=datetime.fromisoformat(date)+timedelta(hours=hour)
    vals=[lookup[start+timedelta(hours=i)] for i in range(10)]
    return lambda t: (float(vals[min(9,max(0,int(t//3600)))]["ALLSKY_SFC_SW_DWN"]),float(vals[min(9,max(0,int(t//3600)))]["T2M"]))
eligible=[d for d in dates if datetime.fromisoformat(d)+timedelta(hours=26) in lookup]
print("ELIGIBLE FULL DAY AND NIGHT",len(eligible),flush=True)
out=[]
for date in eligible:
    if int(date[:4])!=year: continue
    weather=forcing(date,7); ambient=forcing(date,17)
    kw=dict(m=float(c["mass_kg"]),area=float(c["area_m2"]),f=float(c["fday"]),n=640,weather_fn=weather,initial_C=weather(0)[1],night_water_C=ambient(0)[1],low_temperature_floor=0.,charge_at_end=True,boiling_C=95.,night_loss_W_K=1.,night_ambient_fn=lambda t:ambient(t)[1],remove_vessel=True)
    r=simulate(c["sample"],**kw)
    assert r["day_energy_residual_J"]<10 and r["night_energy_residual_J"]<10
    r.update(date=date,candidate=idx,mass_kg=kw["m"],area_m2=kw["area"],fday=kw["f"],day_boiled=math.isfinite(r["day_min"]),night_boiled=math.isfinite(r["night_min"]))
    out.append(r)
    print(r,flush=True)
assert len(out)==sum(int(d[:4])==year for d in eligible)
with open(f"iringa_annual_{idx}_{year}.csv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
print("ANNUAL SHARD COMPLETE",idx,year,len(out),flush=True)
