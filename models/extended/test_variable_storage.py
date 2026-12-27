import csv
from variable_storage import simulate
rows=[]
for sample in ("CS","US","CG","UG"):
    for scenario in ("original","identity"):
        prev=None
        converged=False
        for n in (80,160,320,640,1280,2560):
            r=simulate(sample,scenario,n=n)
            assert r["day_energy_residual_J"]<10
            assert r["night_energy_residual_J"]<10
            r["night_grid_delta_min"]=abs(r["night_min"]-prev["night_min"]) if prev else None
            r["day_grid_delta_min"]=abs(r["day_min"]-prev["day_min"]) if prev else None
            print(r,flush=True)
            rows.append(r)
            if n>=640 and r["night_grid_delta_min"]<.1 and r["day_grid_delta_min"]<.1:
                converged=True
                break
            prev=r
        print("GRID",sample,scenario,"PASS" if converged else "UNRESOLVED",flush=True)
with open("variable_storage_results.csv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("Energy checks PASS; inspect GRID status for each scenario")
