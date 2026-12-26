import csv,json
from pathlib import Path
p=Path('thermal/results')
h=list(csv.DictReader((p/'goyal_calibrated/heating.csv').open()))
s=list(csv.DictReader((p/'goyal_storage_final/storage.csv').open()))
assert len(h)==72 and len(s)==95
def hv(f,series,t):
 return float(next(r['value'] for r in h if int(r['figure'])==f and r['series']==series and float(r['solar_time_h'])==t))
def sv(f,series,x):
 return float(next(r['value'] for r in s if int(r['figure'])==f and r['series']==series and abs(float(r['x_time_h_or_mass_kg'])-x)<1e-6))
checks=[]
for f,series,x,ref in [(13,'without_sheet',20,325),(13,'with_sheet',20,331),(16,'marble',20,362),(16,'cooking_load',20.1,340)]:
 v=sv(f,series,x);checks.append(dict(figure=f,series=series,value=v,reference=ref,absolute_difference=abs(v-ref),status='CONSISTENT' if abs(v-ref)<=1 else 'REVIEW'))
errors=[]
for f,series in [(7,'without_sheet'),(8,'with_sheet')]:
 for k in range(6):
  t=10+.5*k;e=hv(f,'water_experimental',t);m=hv(f,'water_theoretical',t);reported=sv(9,series,t)
  errors.append(dict(figure=f,time=t,reported=reported,calculated=100*(e-m)/e,difference=reported-100*(e-m)/e))
issues=['Figure 5 experimental irradiance maximum differs from narrative range','Absorber series identity requires visual verification','Figure 14 approximate curve extraction and Figure 15 manually assigned bar values require independent axis and label review','Figure 13 measured variable differs between caption and narrative','Figure 16 provenance and time axis require verification','Ambient temperature time series unavailable in extracted dataset']
report=dict(status='REVIEW_REQUIRED',rows=len(h)+len(s),endpoint_checks=checks,relative_error_consistency=errors,issues=issues,release_for_independent_validation=False)
out=p/'goyal_audit';out.mkdir(exist_ok=True);(out/'audit.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
