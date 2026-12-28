"""Operational pilot: monthly median irradiation dates, not annual reliability."""
import sys,csv,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"models/extended"))
from operational_storage import simulate
from physical_storage import simulate as reference
from audit_iringa import audit,forcing
rows=audit()
with (ROOT/"climate/results/iringa_robust_pareto_full.csv").open() as f:
    candidates=[r for r in csv.DictReader(f) if r["robust_pareto"]=="true"]
assert len(candidates)==10
with (ROOT/"climate/iringa/daily_summary.csv").open() as f:
    days=[r for r in csv.DictReader(f) if r["date_EAT"]<"2025-12-31"]
dates=[]
for month in range(1,13):
    group=sorted((r for r in days if int(r["date_EAT"][5:7])==month),key=lambda r:float(r["solar_kWh_m2"]))
    dates.append(group[len(group)//2]["date_EAT"])
out=[]
for c in candidates:
    for date in dates:
        weather=forcing(rows,date); ambient=forcing(rows,date,start_hour=17)
        initial=weather(0)[1]
        kw=dict(m=float(c["mass_kg"]),area=float(c["area_m2"]),f=float(c["fday"]),n=640,weather_fn=weather,initial_C=initial,night_water_C=ambient(0)[1],low_temperature_floor=0.,charge_at_end=True,boiling_C=95.,night_loss_W_K=1.,night_ambient_fn=lambda t:ambient(t)[1])
        for remove in (False,True):
            r=simulate(c["sample"],**kw,remove_vessel=remove)
            if not remove and date==dates[0]:
                b=reference(c["sample"],**kw)
                for key in ("day_min","night_min"):
                    assert (math.isinf(r[key]) and math.isinf(b[key])) or abs(r[key]-b[key])<.1
            assert r["day_energy_residual_J"]<10 and r["night_energy_residual_J"]<10
            r.update(date=date,mass_kg=kw["m"],area_m2=kw["area"],fday=kw["f"],remove_vessel=remove,day_boiled=math.isfinite(r["day_min"]),night_boiled=math.isfinite(r["night_min"]))
            out.append(r);print(r,flush=True)
with open("iringa_operational_pilot.csv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
assert len(out)==240
print("OPERATIONAL PILOT COMPLETE",len(out))
