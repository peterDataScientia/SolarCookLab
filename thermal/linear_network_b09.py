import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
out=Path("thermal/results/b09");out.mkdir(parents=True,exist_ok=True)
# Independent manufactured linear network benchmark, not a reproduction of Verma.
# Exact solution from augmented matrix exponential, with constant forcing.
C=np.array([1815.,362.,14.,150.,6279.,3810.4])
edges=[(0,2,2.),(1,2,3.),(2,3,1.),(1,3,4.),(3,4,8.),(1,5,2.),(5,2,1.)]
t=np.linspace(0,9000,61);y0=np.full(len(C),307.)
results=[]
for sheet in (False,True):
 cap=np.r_[C,243.] if sheet else C
 links=edges+([(6,0,2.),(6,2,1.),(6,1,1.)] if sheet else [])
 n=len(cap);M=np.zeros((n,n));b=np.zeros(n)
 for i,j,h in links:
  M[i,i]-=h;M[j,j]-=h;M[i,j]+=h;M[j,i]+=h
 M[0,0]-=3.;b[0]+=3*298.;M[1,1]-=.8;b[1]+=.8*298.
 b[6 if sheet else 1]+=100.
 mat=np.zeros((n+1,n+1));mat[:n,:n]=M/cap[:,None];mat[:n,n]=b/cap
 initial=np.r_[np.full(n,307.),1.]
 exact=np.array([(expm(mat*s)@initial)[:n] for s in t]).T
 def rhs(s,y):
  q=np.zeros(n)
  for i,j,h in links:
   f=h*(y[i]-y[j]);q[i]-=f;q[j]+=f
  q[0]-=3*(y[0]-298);q[1]-=.8*(y[1]-298);q[6 if sheet else 1]+=100
  return q/cap
 sol=solve_ivp(rhs,(0,t[-1]),initial[:n],t_eval=t,method="BDF",rtol=1e-9,atol=1e-10)
 assert sol.success
 err=float(np.max(abs(sol.y-exact)));assert err<1e-3
 results.append(dict(sheet=sheet,max_error_K=err))
report=dict(scope="Manufactured linear network test of BDF integration and exchange sign convention; not direct B08 nonlinear solver verification, not Verma reproduction or experimental validation.",results=results)
(out/"verification.json").write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
