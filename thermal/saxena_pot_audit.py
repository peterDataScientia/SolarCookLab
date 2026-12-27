import math,csv
from pathlib import Path
rows=[(1,795.5,30.5,.215,1.586,86.7,20.3),(2,801.1,33.9,.222,1.843,85.9,18.6),(3,797.7,33.6,.207,1.545,86.4,22.1),(4,796.6,34.2,.224,1.854,85.8,18.7)]
r,h,t,rho,cp=.06,.08,.001,8000,500
pot=2*rho*t*(2*math.pi*r*h+math.pi*r*r)
lid=2*rho*t*math.pi*r*r
out=[]
for name,m in [('water',0),('pots',pot),('pots_lids',pot+lid)]:
 for day,g,ta,a,b,tr,hr in rows:
  C=.96*4184+m*cp
  T=ta+g*a/b
  k=C/(.38*b*60)
  x=k*math.log((T-50)/(T-95))
  y=k*math.log((95-ta)/(85-ta))
  out.append(dict(case=name,day=day,capacity_J_K=C,heating_min=x,cooling_min=y,published_heating=tr,published_cooling=hr))
  print(name,day,round(x,3),round(y,3))
p=Path('thermal/results/saxena_pots');p.mkdir(parents=True,exist_ok=True)
with (p/'audit.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
print('Sensitivity only: assumed steel properties, ideal geometry, lid thickness, zero cooling irradiance; no independent validation.')
