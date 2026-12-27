import csv
from variable_storage import simulate
rows=[]
for sample in ("CS","US","CG","UG"):
    for scenario in ("original","identity"):
        for n in (40,80):
            r=simulate(sample,scenario,n=n)
            print(r,flush=True)
            assert r["day_energy_residual_J"]<10
            assert r["night_energy_residual_J"]<10
            rows.append(r)
with open("variable_storage_results.csv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("Energy checks PASS; grid differences require review")
