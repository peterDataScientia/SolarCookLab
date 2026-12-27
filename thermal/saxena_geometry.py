"""Geometry and resistance audit; no parameter fitting or held-out selection."""
import numpy as np
import pandas as pd
from pathlib import Path
L,W,D=.38,.40,.10
m,rho,k,cp=2.47,3186,1.16,930
t=.005
Ab=L*W
As=2*(L+W)*D
Vsolid=m/rho
rows=[]
for label,A,V in [('base_only',Ab,Ab*t),('base_and_sides',Ab+As,(L+2*t)*(W+2*t)*(D+t)-L*W*D)]:
    print(label,'area',A,'volume',V,'implied bulk density',m/V,'implied porosity',1-Vsolid/V)
    for por in (0,.2,.4,.6):
        thick=Vsolid/(A*(1-por))
        rows.append(dict(geometry=label,porosity_assumed=por,required_thickness_m=thick,nominal_volume_m3=V,nominal_implied_porosity=1-Vsolid/V))
# Stage 07 area-normalized contact resistance versus bulk conduction.
rr=[]
for keff in (.2,1.16):
    for rc in (.05,.2,.8):
        bulk=t/keff
        rr.append(dict(k_eff=keff,Rcontact_area=rc,Rbulk_area=bulk,contact_fraction=rc/(rc+bulk),equivalent_air_gap_m=rc*.026,Hps=Ab/(rc+bulk)))
        print(rr[-1])
# Nominal layer thickness is approximate; geometry variants not measurements.
out=Path('thermal/results/saxena_geometry');out.mkdir(parents=True,exist_ok=True)
pd.DataFrame(rows).to_csv(out/'geometry.csv',index=False)
pd.DataFrame(rr).to_csv(out/'resistance.csv',index=False)
print('Thermal capacity J/K',m*cp,'solid volume m3',Vsolid)
print('Contact resistance not reported; equivalent air gap is a conduction-only analogy, not actual gap. No validated contact parameter can be inferred.')
