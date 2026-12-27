import pandas as pd
from pathlib import Path
rows=[]
def add(name,V,rho,cp,notes):
 rows.append(dict(component=name,volume_m3=V,density=rho,cp=cp,mass_kg=V*rho,capacity_J_K=V*rho*cp,notes=notes))
add('absorber',(.38*.4+2*(.38+.4)*.1)*.0005,2700,900,'rectangular tray; assumed Al properties')
add('water',.00096,1000,4184,'reported mass and cp')
add('rock',2.47/3186,3186,930,'reported mass; midpoint cp')
add('pots',.663504/8000,8000,500,'two idealized thin wall pots; assumed steel properties')
for t in (.001,.002):
 add('double_glass_'+str(t),2*.4*.42*t,2500,800,'table/text thickness alternatives; assumed glass properties')
# Shell geometry for insulation only; nominal area times thickness, neglect corners.
for t in (.02,.05):
 for rho in (16,48):
  add('wool_'+str(t)+'_'+str(rho),.308*t,rho,840,'assumed density and cp; nominal shell volume, not verified fit')
for t in (.002,.004):
 add('reflector_'+str(t),.41*.43*t,2500,800,'assumed glass mirror thickness; external, not automatically coupled')
d=pd.DataFrame(rows)
out=Path('thermal/results/saxena_capacity');out.mkdir(parents=True,exist_ok=True)
d.to_csv(out/'components.csv',index=False)
print(d.to_string(index=False))
print('Outer body material, thickness, mass and coupling not established in reported dimensions. No assigned body capacity.')
print('Glass and insulation temperatures differ from absorber; do not sum all capacities into absorber. Reflector external.')
