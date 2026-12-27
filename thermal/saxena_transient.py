import math,csv
from pathlib import Path
# PDF vector marker extraction, Figure 3a page 6; not instrument raw data.
rows=[(1,795.5,30.5,.215,1.586,[]),(2,801.1,33.9,.222,1.843,[]),(3,797.7,33.6,.207,1.545,[]),(4,796.6,34.2,.224,1.854,[])]
with open('thermal/data/saxena_fig3a_vector.csv') as f:
 for rec in csv.DictReader(f): rows[int(rec['day'])-1][-1].append(float(rec['temperature_C']))
out=[]
for name,C in [('water',4016.64),('pots',4348.39),('pots_lids',4438.87)]:
 for day,g,ta,a,b,obs in rows:
  T=ta+g*a/b
  errors=[]
  for i,y in enumerate(obs):
   t=i*15
   pred=T+(obs[0]-T)*math.exp(-.38*b*t*60/C)
   errors.append(pred-y)
   out.append(dict(case=name,day=day,time_min=t,observed_vector_C=y,predicted_C=pred,residual_C=pred-y))
  print(name,day,'RMSE',round(math.sqrt(sum(e*e for e in errors)/len(errors)),3),'MAE',round(sum(abs(e) for e in errors)/len(errors),3))
p=Path('thermal/results/saxena_transient');p.mkdir(parents=True,exist_ok=True)
with (p/'profiles.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
print('PDF vector digitization; same-day empirical coefficients; constant mean forcing; not independent validation.')
