import fitz, csv, hashlib, json, sys
from pathlib import Path
p=Path(sys.argv[1]); out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
d=fitz.open(p)
figs={9:(7,0,507.206,2.2,397.579,2.7),12:(8,0,392.981,2.4,282.322,3.4),14:(8,1,191.492,.60,96.348,.80),16:(9,0,205.901,1.6,91.687,2.4)}
colors={'CS':(.318,.318,.318),'US':(.945,.251,.251),'CG':(.102,.435,.875),'UG':(.216,.678,.420)}
vals={}; audit=[]
for f,(page,right,y0,v0,y1,v1) in figs.items():
 for s,col in colors.items():
  paths=[a for a in d[page].get_drawings() if a['type']=='s' and a['color'] and max(abs(a['color'][i]-col[i]) for i in range(3))<.003 and len(a['items'])==3 and (a['rect'].x0>300)==bool(right)]
  assert len(paths)==1,(f,s,len(paths)); a=paths[0]; pts=[a['items'][0][1]]+[i[2] for i in a['items']]; assert all(i[0]=='l' for i in a['items'])
  for t,pt in zip([20,65,100,165],pts):
   vals.setdefault((s,t),{})[f]=v0+(pt.y-y0)*(v1-v0)/(y1-y0)
   audit.append([f,s,t,pt.x,pt.y])
with (out/'vector_points.csv').open('w') as h:
 w=csv.writer(h);w.writerow(['figure','sample','temperature_C','pdf_x','pdf_y']);w.writerows(audit)
rows=[]
for (s,t),v in sorted(vals.items()):
 rho=v[9]*1000;cv=v[12];alpha=v[14];k=v[16];cp=cv*1e6/rho;err=100*(k-cv*alpha)/k;rows.append([s,t,round(rho,1),round(cp,1),round(cv,4),round(alpha,5),round(k,4),round(err,3)])
with (out/'vector_properties.csv').open('w') as h:
 w=csv.writer(h);w.writerow(['sample','temperature_C','density_kg_m3','cp_derived_J_kg_K','Cv_MJ_m3_K','alpha_mm2_s','k_W_m_K','closure_error_pct']);w.writerows(rows)
report={'pdf_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'rows':len(rows),'max_abs_closure_pct':max(abs(r[-1]) for r in rows),'method':'PDF vector vertices; Cp derived; no extrapolation; closure is not independent validation'}
(out/'audit.json').write_text(json.dumps(report,indent=2));print(report)
assert len(rows)==16
assert report['max_abs_closure_pct']<2
