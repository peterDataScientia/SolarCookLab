"""Exploratory design screening, not final optimization."""
import sys,csv,math,itertools
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"models/extended"))
from variable_storage import simulate
from audit_iringa import audit,forcing
rows=audit()
out=[]
for date,sample,m,area,f in itertools.product(("2022-01-20","2022-02-03","2022-03-25"),("CS","US","CG","UG"),(10,15,20),(.16,.24,.32),(.2,.3,.4)):
    weather=forcing(rows,date)
    initial=weather(0)[1]
    r=simulate(sample,m=m,area=area,f=f,n=80,weather_fn=weather,initial_C=initial,night_water_C=initial,boiling_C=95.,low_temperature_floor=0.,charge_at_end=True)
    assert r["day_energy_residual_J"]<10 and r["night_energy_residual_J"]<10
    r.update(date=date,mass_kg=m,area_m2=area,fday=f,day_boiled=math.isfinite(r["day_min"]),night_boiled=math.isfinite(r["night_min"]))
    out.append(r)
    print(r,flush=True)
with open("iringa_screen.csv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
print("SCREEN COMPLETE",len(out))
