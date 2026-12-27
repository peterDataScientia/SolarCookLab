import pandas as pd
import numpy as np
from pathlib import Path
p=Path('prior/tanzania_control')
out=Path('pareto');out.mkdir(exist_ok=True)
d=pd.read_csv(p/'comparison.csv')
a=pd.read_csv(p/'paired_cooling_control.csv')
b=pd.read_csv(p/'paired_heating_control.csv')
keys=['date','quantile','parameter_set']
groups=['volume_factor','sample']
assert len(d)==6912
assert not d.duplicated(keys+groups).any()
success=d.assign(hit=d.status.eq('reached_95')).groupby(groups).hit.mean()
# Compare all 16 configurations on the same complete scenarios per control and ambient.
rows=[]
for (control,ambient),g in a.groupby(['control','ambient_C']):
 h=b[b.control==control]
 metrics=['retention_min_delta','water_180min_C_delta']
 g=g.merge(h[keys+groups+['heating_delta_min']],on=keys+groups,validate='one_to_one')
 g=g.dropna(subset=metrics+['heating_delta_min'])
 counts=g.groupby(keys).size()
 g=g.merge(counts[counts==16].rename('n').reset_index(),on=keys)
 assert len(g)>0
 for (factor,sample),z in g.groupby(groups):
  rows.append(dict(control=control,ambient_C=ambient,volume_factor=factor,sample=sample,n=len(z),heating_delta_min=z.heating_delta_min.mean(),retention_delta_min=z.retention_min_delta.mean(),water180_delta_C=z.water_180min_C_delta.mean(),success_fraction=success.loc[(factor,sample)]))
r=pd.DataFrame(rows)
r['pareto']=False
for _,g in r.groupby(['control','ambient_C']):
 x=g[['heating_delta_min','retention_delta_min','water180_delta_C','success_fraction']].to_numpy()*[1,-1,-1,-1]
 for i,idx in enumerate(g.index):
  r.loc[idx,'pareto']=not np.any(np.all(x<=x[i],axis=1)&np.any(x<x[i],axis=1))
r.to_csv(out/'pareto_all.csv',index=False)
print(r.to_string(index=False))
print('Front membership across six control/ambient combinations')
print(r.groupby(groups).pareto.sum().to_string())
print('Conditional common-case means; success fraction uses all 432 scenarios per configuration. No weights, no statistical confidence claim.')
