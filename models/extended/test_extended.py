import csv
from pathlib import Path
from extended_storage import simulate
from solar_box_model import SolarBoxCookerModel
p=Path(__file__).parent/'generated'
p.mkdir(exist_ok=True)
b=SolarBoxCookerModel().simulate()
r=simulate(k=1e6,n=20)
for a,c in [('day_min','day_cooking_min'),('peak_mean_C','peak_storage_C'),('night_min','night_cooking_min')]:
    assert abs(r[a]-b[c])<.1,(a,r[a],b[c])
print('PASS baseline recovery')
rows=[simulate(n=n) for n in [10,20,40,80,160,320,640]]
assert abs(rows[-1]['night_min']-rows[-2]['night_min'])<.1
print('PASS grid convergence')
for row in rows+[r]:
    assert max(row['day_energy_residual_J'],row['night_energy_residual_J'])<.1
print('PASS energy conservation')
with (p/'extended_grid_refinement.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
with (p/'extended_verification.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows[:4]+[r])
