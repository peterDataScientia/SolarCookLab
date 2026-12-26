import csv,json,itertools,math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
out=Path("thermal/results/b08");out.mkdir(parents=True,exist_ok=True)
g=json.load(open("thermal/data/goyal_reconciled.json"))["geometry"]
obs=list(csv.DictReader(open("thermal/results/goyal_calibrated/heating.csv")))
weather=list(csv.DictReader(open("thermal/results/b07b/weather.csv")))
sigma=5.670374419e-8
A=g["marble_m"][0]*g["marble_m"][1];L=g["marble_m"][2];m=g["marble_mass_kg"];cp=g["marble_cp"];k=g["marble_k"]
Aa=g["absorber_base_m2"];At=g["absorber_nominal_total_m2"];Ag=g["glazing_nominal_m2"]
r=g["pot_diameter_m"]/2; hp=g["pot_height_m"];Ap=2*math.pi*r*r; As=2*(2*math.pi*r*hp+math.pi*r*r)
pressure=101325*(1-2.25577e-5*1224.27)**5.25588
Tb=1/(1/373.15-461.5/2257000*math.log(pressure/101325))
def air(T):
 rho=pressure/(287.05*T);mu=1.716e-5*(T/273.15)**1.5*(273.15+111)/(T+111);ka=.0241*(T/273.15)**.9
 return mu/rho,ka/(rho*1006),ka
def gap(a,b,d):
 T=(a+b)/2;nu,al,ka=air(T);Ra=9.81*max(a-b,0)*d**3/(T*nu*al)
 Nu=1 if Ra<=1708 else 1+1.44*max(0,1-1708/Ra)+max(0,(Ra/5830)**(1/3)-1)
 return ka*Nu/d
def conv(a,b,d):
 T=(a+b)/2;nu,al,ka=air(T);Ra=9.81*abs(a-b)*d**3/(T*nu*al);Pr=nu/al
 return ka/d*(.825+.387*Ra**(1/6)/(1+(.492/Pr)**(9/16))**(8/27))**2
def rad(a,b,area,e1,e2):
 return sigma*area/(1/e1+1/e2-1)*(a**4-b**4)
t=np.arange(6)*1800.;rows=[];profiles=[]
for arr in (1,2):
 G=np.array([float(x["value"]) for x in obs if int(x["figure"])==4+arr and x["series"]=="solar_experimental"])
 W=np.array([float(x["value"]) for x in obs if int(x["figure"])==6+arr and x["series"]=="water_experimental"])
 met=[x for x in weather if x["utc"].startswith("2022110"+str(3+arr))]
 assert len(G)==len(W)==6 and len(met)==24
 for factor,thick,aperture,contact,ins in itertools.product((1.,2.),(.0005,.0015),(Aa,Ag),(100.,500.),(.04,.08)):
  for n in (20,40):
   # Nodes glass, absorber, air, pot, water, optional sheet; then marble.
   N=5+(arr==2);dx=L/n;cs=m*cp/n
   C=np.array([Ag*.005*2500*750,At*.0004*8960*385,.35*.35*.1*pressure/(287.05*307)*1006,As*thick*8000*500,1.5*4186]+([g["sheet_nominal_m2"]*.0004*2700*900] if arr==2 else []))
   def rhs(s,y):
    gl,ab,ai,po,wa=y[:5];z=y[N:N+n];sh=y[5] if arr==2 else gl
    hour=10+s/3600-74.9541/15-.27
    Ta,wind,lw=[np.interp(hour,np.arange(24),[float(x[key])+offset for x in met]) for key,offset in [("T2M",273.15),("WS2M",0),("ALLSKY_SFC_LW_DWN",0)]]
    q=np.zeros(N+n);solar=np.interp(s,t,G)*factor*aperture*.75*(.2 if arr==2 else .82);q[5 if arr==2 else 1]+=solar
    def ex(i,j,f):q[i]-=f;q[j]+=f
    # Enclosure convection represented by air node and vertical-plate proxy, not a resolved cavity flow.
    for i,area,d in [(0,aperture,.35),(1,At,.1),(3,As,.07)]+([(5,Aa,.35)] if arr==2 else []):
     ex(i,2,conv(y[i],ai,d)*area*(y[i]-ai))
    ex(1,3,contact*Ap*(ab-po))
    # Liquid-side heat transfer is an explicit uncertain effective film.
    ex(3,4,200*As*(po-wa))
    ex(1,N,(ab-z[0])/(1/(contact*A)+dx/(2*k*A)))
    ex(N+n-1,2,conv(z[-1],ai,.15)*A*(z[-1]-ai))
    for j in range(n-1):ex(N+j,N+j+1,k*A/dx*(z[j]-z[j+1]))
    target=5 if arr==2 else 0
    ex(1,target,rad(ab,y[target],max(0,Aa-A-Ap),.8,.2 if arr==2 else .85))
    ex(3,target,rad(po,y[target],Ap,.8,.2 if arr==2 else .85))
    ex(N+n-1,target,rad(z[-1],y[target],A,.9,.2 if arr==2 else .85))
    if arr==2:
     ex(5,0,Aa*gap(sh,gl,.02)*(sh-gl)+rad(sh,gl,Aa,.2,.85))
    nu,al,ka=air((gl+Ta)/2);Re=max(0,wind)*.44/nu;Pr=nu/al
    hf=.664*Re**.5*Pr**(1/3)*ka/.44
    hn=conv(gl,Ta,.44) # vertical proxy, not horizontal validated correlation
    lossG=Ag*((hf**3+hn**3)**(1/3)*(gl-Ta)+.85*(sigma*gl**4-lw))
    lossA=.04*At/ins*(ab-Ta)
    q[0]-=lossG;q[1]-=lossA
    return np.r_[q[:N]/C,q[N:]/cs,solar-lossG-lossA]
   sol=solve_ivp(rhs,(0,t[-1]),np.r_[np.full(N+n,307.),0.],t_eval=t,method="BDF",rtol=1e-7,atol=1e-8)
   assert sol.success
   energy=C@(sol.y[:N]-307)+cs*np.sum(sol.y[N:N+n]-307,axis=0)
   residual=float(np.max(abs(energy-sol.y[-1])));assert residual<.1
   pred=sol.y[4];row=dict(arrangement=arr,factor=factor,pot_thickness_m=thick,aperture_m2=aperture,contact_h=contact,insulation_m=ins,cells=n,rmse_K=float(np.sqrt(np.mean((pred-W)**2))),final_water_K=float(pred[-1]),boiling_flag=bool(max(pred)>=Tb),energy_residual_J=residual)
   rows.append(row)
   if n==40:
    for j in range(6):profiles.append(dict(**row,time_h=10+j*.5,observed_K=W[j],predicted_K=pred[j],glass_K=sol.y[0,j],absorber_K=sol.y[1,j],air_K=sol.y[2,j],pot_K=sol.y[3,j],sheet_K=sol.y[5,j] if arr==2 else None,marble_K=np.mean(sol.y[N:N+n,j])))
for name,data in [("scenarios",rows),("profiles",profiles)]:
 with (out/(name+".csv")).open("w") as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
summary=dict(scope="Exploratory B08 prototype; not validated. Registry geometry, distinct sheet node, assumed sheet absorptivity/emissivity, contact and liquid film, nominal air volume, insulation, view factor proxies, gap and external convection proxies. No phase change; boiling flagged. Solar multiplier and aperture scenarios unresolved. NASA weather reconstructed.",pressure_Pa=pressure,estimated_boiling_K=Tb,cases=len(rows),max_energy_residual_J=max(x["energy_residual_J"] for x in rows),max_grid_difference_K=max(abs(rows[i]["final_water_K"]-rows[i+1]["final_water_K"]) for i in range(0,len(rows),2)))
for a in (1,2):
 valid=[x for x in rows if x["arrangement"]==a and x["cells"]==40 and not x["boiling_flag"]]
 summary[str(a)]=dict(nonboiling=len(valid),rmse_range_K=[min(x["rmse_K"] for x in valid),max(x["rmse_K"] for x in valid)] if valid else None)
(out/"summary.json").write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
