"""Cross-climate feasibility verification of P10-successful designs."""
import sys,csv,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"models/extended"))
from variable_storage import simulate
from audit_iringa import audit,forcing
rows=audit()
with (ROOT/"climate/results/iringa_p10_expanded_run_52156875095.csv").open() as f:
    candidates=[r for r in csv.DictReader(f) if r["day_boiled"]=="true" and r["night_boiled"]=="true"]
assert len(candidates)==104
out=[]
for c in candidates:
    for date in ("2022-02-03","2022-03-25"):
        weather=forcing(rows,date);initial=weather(0)[1]
        m=float(c["mass_kg"]);area=float(c["area_m2"]);f=float(c["fday"])
        r=simulate(c["sample"],m=m,area=area,f=f,n=80,weather_fn=weather,initial_C=initial,night_water_C=initial,boiling_C=95.,low_temperature_floor=0.,charge_at_end=True)
        assert r["day_energy_residual_J"]<10 and r["night_energy_residual_J"]<10
        r.update(date=date,mass_kg=m,area_m2=area,fday=f,day_boiled=math.isfinite(r["day_min"]),night_boiled=math.isfinite(r["night_min"]))
        out.append(r);print(r,flush=True)
with open("iringa_cross_climate.csv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
assert len(out)==208
print("CROSS CLIMATE COMPLETE",len(out))
