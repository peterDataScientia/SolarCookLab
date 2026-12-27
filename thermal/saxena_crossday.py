import math,csv
from pathlib import Path
# PDF vector marker extraction, Figure 3a page 6; not instrument raw data.
rows=[(1,795.5,30.5,.215,1.586,[]),(2,801.1,33.9,.222,1.843,[]),(3,797.7,33.6,.207,1.545,[]),(4,796.6,34.2,.224,1.854,[])]
with open('thermal/data/saxena_fig3a_vector.csv') as f:
 for rec in csv.DictReader(f): rows[int(rec['day'])-1][-1].append(float(rec['temperature_C']))
out=[];metrics=[]
for name,C in [('water',4016.64),('pots',4348.39),('pots_lids',4438.87)]:
 for train,_,_,a,b,_ in rows:
  for test,g,ta,_,_,obs in rows:
   if train==test:continue
   T=ta+g*a/b
   err=[]
   for i,y in enumerate(obs):
    pred=T+(obs[0]-T)*math.exp(-.38*b*i*15*60/C)
    out.append(dict(case=name,train_day=train,test_day=test,time_min=i*15,observed_vector_C=y,predicted_C=pred))
    if i:err.append(pred-y)
   rmse=math.sqrt(sum(e*e for e in err)/len(err));mae=sum(abs(e) for e in err)/len(err)
   metrics.append(dict(case=name,train_day=train,test_day=test,RMSE_C=rmse,MAE_C=mae))
   print(name,train,test,round(rmse,3),round(mae,3))
p=Path('thermal/results/saxena_crossday');p.mkdir(parents=True,exist_ok=True)
for filename,data in [('profiles.csv',out),('metrics.csv',metrics)]:
 with (p/filename).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
for name in ['water','pots','pots_lids']:
 m=[r for r in metrics if r['case']==name]
 print('SUMMARY',name,'mean RMSE',sum(r['RMSE_C'] for r in m)/len(m))
print('Conditional cross-day transfer using target-day mean weather and initial temperature. Initial point excluded from metrics. PDF vector digitization, no independent external validation.')
