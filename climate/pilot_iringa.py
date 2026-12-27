"""Exploratory pilot only: no local pressure or hourly timestamp validation."""
import sys,csv,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"models/extended"))
from variable_storage import simulate
from audit_iringa import audit,forcing
rows=audit()
with (ROOT/"climate/iringa/daily_summary.csv").open() as f:
    days=sorted(csv.DictReader(f),key=lambda r:float(r["solar_kWh_m2"]))
results=[]
for q in (.1,.5,.9):
    d=days[round(q*(len(days)-1))]
    date=d["date_EAT"]
    weather=forcing(rows,date)
    initial=weather(0)[1]
    for sample in ("CS","US","CG","UG"):
        for boiling in (95.,100.):
            r=simulate(sample,n=80,weather_fn=weather,initial_C=initial,night_water_C=initial,boiling_C=boiling,low_temperature_floor=0.)
            assert r["day_energy_residual_J"]<10 and r["night_energy_residual_J"]<10
            r.update(date=date,solar_quantile=q,daily_solar_kWh_m2=d["solar_kWh_m2"],initial_C=initial,boiling_C=boiling,day_boiled=math.isfinite(r["day_min"]),night_boiled=math.isfinite(r["night_min"]))
            print(r,flush=True);results.append(r)
with open("iringa_pilot.csv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(results[0]));w.writeheader();w.writerows(results)
print("PILOT COMPLETE",len(results))
