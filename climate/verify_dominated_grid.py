"""Grid refinement of remaining 82 initially dominated designs on all three selected days."""
import sys,csv,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"models/extended"))
from variable_storage import simulate
from audit_iringa import audit,forcing
rows=audit()
with (ROOT/"climate/results/iringa_pareto_feasible.csv").open() as f:
    candidates=[r for r in csv.DictReader(f) if r["pareto"]=="false"]
assert len(candidates)==82
out=[]; unresolved=0
for c in candidates:
    for date in ("2022-01-20","2022-02-03","2022-03-25"):
        weather=forcing(rows,date);initial=weather(0)[1]
        m=float(c["mass_kg"]);area=float(c["area_m2"]);f=float(c["fday"])
        prev=None; passed=False
        for n in (320,640,1280,2560):
            r=simulate(c["sample"],m=m,area=area,f=f,n=n,weather_fn=weather,initial_C=initial,night_water_C=initial,boiling_C=95.,low_temperature_floor=0.,charge_at_end=True)
            finite=math.isfinite(r["day_min"]) and math.isfinite(r["night_min"])
            dd=abs(r["day_min"]-prev["day_min"]) if prev and finite and math.isfinite(prev["day_min"]) else math.inf
            dn=abs(r["night_min"]-prev["night_min"]) if prev and finite and math.isfinite(prev["night_min"]) else math.inf
            passed=n>=640 and dd<.1 and dn<.1 and r["day_energy_residual_J"]<10 and r["night_energy_residual_J"]<10
            r.update(date=date,mass_kg=m,area_m2=area,fday=f,day_delta_min=dd,night_delta_min=dn,grid_pass=passed)
            out.append(r);print(r,flush=True);prev=r
            if passed: break
        unresolved+=not passed
with open("iringa_dominated_grid.csv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
print("GRID COMPLETE",len(out),"CASES",246,"UNRESOLVED",unresolved)
assert unresolved==0
