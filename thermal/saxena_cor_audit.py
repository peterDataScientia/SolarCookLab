"""Saxena 2026 Appendix A audit; no fitted parameters added."""
import csv, math
from pathlib import Path
rows=[(1,795.5,30.5,.215,1.586,.135,137.8,86.7,20.3,88,23),(2,801.1,33.9,.222,1.843,.120,130,85.9,18.6,87,22),(3,797.7,33.6,.207,1.545,.133,139.7,86.4,22.1,90,25),(4,796.6,34.2,.224,1.854,.120,129.8,85.8,18.7,91,21)]
out=[]
for day,g,ta,a,b,cor_pub,t_pub,tr_pub,th_pub,tr_obs,th_obs in rows:
    for mode,cor in [('ratio',a/b),('printed_COR',cor_pub)]:
        tmax=ta+g*cor
        tau=.96*4184*cor/(.38*a)/60
        tr=tau*math.log((tmax-50)/(tmax-95))
        # Eq 5 assumes zero irradiance during retention.
        th=tau*math.log((95-ta)/(85-ta))
        out.append(dict(day=day,mode=mode,COR=cor,COR_published=cor_pub,Tmax_C=tmax,Tmax_published_C=t_pub,cooking_min=tr,cooking_published_min=tr_pub,cooking_observed_min=tr_obs,retention_min=th,retention_published_min=th_pub,retention_observed_min=th_obs,implied_capacity_ratio=tr_pub/tr))
p=Path('thermal/results/saxena_cor');p.mkdir(parents=True,exist_ok=True)
with (p/'audit.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
for r in out: print(r)
print('AUDIT ONLY: empirical coefficients from published fits; not independent validation. Effective heat capacity and retention irradiance unresolved.')
