import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
import csv
from pathlib import Path
k,rho,cp,L=2.5,2700.,600.,.04
alpha=k/(rho*cp); t=300.; rows=[]
for n in [10,20,40,80,160,320]:
    dx=L/n; x=(np.arange(n)+.5)*dx
    d=np.full(n,-2.);d[[0,-1]]=-1
    M=alpha/dx**2*diags([np.ones(n-1),d,np.ones(n-1)],[-1,0,1],format='csr')
    y0=100+20*np.sinc(1/(2*n))*np.cos(np.pi*x/L)
    exact=100+(y0-100)*np.exp(-alpha*(np.pi/L)**2*t)
    y=expm_multiply(M*t,y0)
    rows.append([n,np.max(abs(y-exact)),abs(y.mean()-y0.mean())])
assert rows[-1][1]<.001 and rows[-1][2]<1e-6
assert all(3.8<rows[i-1][1]/rows[i][1]<4.2 for i in range(1,len(rows)))
p=Path(__file__).parent/'generated';p.mkdir(exist_ok=True)
with (p/'extended_analytical_test.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['cells','max_error_C','mean_temperature_drift_C']);w.writerows(rows)
print('PASS analytical conduction benchmark')
