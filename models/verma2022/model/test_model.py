import joblib, pickle, csv, numpy as np
from pathlib import Path
p=Path(__file__).parent
with (p/'Verma2022.pkl').open('rb') as f: pm=pickle.load(f)
for model in [joblib.load(p/'Verma2022.joblib'),pm]:
    with (p.parent/'results'/'verma_results.csv').open() as f:
        for row in csv.DictReader(f):
            r=model.simulate(storage_mass=float(row['mass_kg']),fday=float(row['fday']))
            for a,b in [('day_cooking_min','computed_day_min'),('peak_storage_C','coupled_peak_C'),('night_cooking_min','night_min_f02')]:
                assert np.isclose(r[a],float(row[b]),rtol=1e-7,atol=1e-6),(a,r[a],row[b])
            print('PASS',row['mass_kg'],row['fday'],r['day_cooking_min'],r['peak_storage_C'],r['night_cooking_min'])
