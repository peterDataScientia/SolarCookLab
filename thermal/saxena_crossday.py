import math,csv
from pathlib import Path
# Preliminary Figure 3a manual digitization; precision audit remains pending.
rows=[(1,795.5,30.5,.215,1.586,[29,40,53,62,72,81,86,92,97]),(2,801.1,33.9,.222,1.843,[30,43,56,64,75,83,89,93,99]),(3,797.7,33.6,.207,1.545,[30,41,52,63,72,81,87,92,98]),(4,796.6,34.2,.224,1.854,[30,43,57,65,76,84,90,95,99])]
out=[];metrics=[]
for name,C in [('water',4016.64),('pots',4348.39),('pots_lids',4438.87)]:
 for train,_,_,a,b,_ in rows:
  for test,g,ta,_,_,obs in rows:
   if train==test:continue
   T=ta+g*a/b
   err=[]
   for i,y in enumerate(obs):
    pred=T+(obs[0]-T)*math.exp(-.38*b*i*15*60/C)
    out.append(dict(case=name,train_day=train,test_day=test,time_min=i*15,observed_approx_C=y,predicted_C=pred))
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
print('Conditional cross-day transfer using target-day mean weather and initial temperature. Initial point excluded from metrics. Preliminary digitization, no independent external validation.')
