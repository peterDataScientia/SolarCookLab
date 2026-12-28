"""Physical sensitivity, not calibrated heat-loss or boiling-point validation."""
import sys,csv,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"models/extended"))
from physical_storage import simulate
from variable_storage import simulate as baseline
from audit_iringa import audit,forcing
rows=audit()
with (ROOT/"climate/results/iringa_pareto_full_grid640.csv").open() as f:
    candidates=[r for r in csv.DictReader(f) if r["pareto"]=="false"]
assert len(candidates)==82
out=[]
for c in candidates:
    for date in ("2022-01-20","2022-02-03","2022-03-25"):
        weather=forcing(rows,date); ambient=forcing(rows,date,start_hour=17)
        initial=weather(0)[1]
        kw=dict(m=float(c["mass_kg"]),area=float(c["area_m2"]),f=float(c["fday"]),n=640,weather_fn=weather,initial_C=initial,night_water_C=initial,low_temperature_floor=0.,charge_at_end=True)
        for boiling in (94.,95.,96.):
            for loss in (0.,.25,.5,1.):
                r=simulate(c["sample"],**kw,boiling_C=boiling,night_loss_W_K=loss,night_ambient_fn=lambda t:ambient(t)[1])
                if boiling==95 and loss==0:
                    b=baseline(c["sample"],**kw,boiling_C=95.)
                    assert abs(r["day_min"]-b["day_min"])<.1 and abs(r["night_min"]-b["night_min"])<.1
                assert r["day_energy_residual_J"]<10 and r["night_energy_residual_J"]<10
                r.update(date=date,mass_kg=kw["m"],area_m2=kw["area"],fday=kw["f"],boiling_C=boiling,day_boiled=math.isfinite(r["day_min"]),night_boiled=math.isfinite(r["night_min"]))
                out.append(r);print(r,flush=True)
with open("iringa_physical_remaining.csv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
assert len(out)==2952
print("PHYSICAL SENSITIVITY COMPLETE",len(out))
