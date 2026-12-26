import csv,json
from pathlib import Path
p=Path('thermal/results');out=p/'goyal_resolution';out.mkdir(exist_ok=True)
h=list(csv.DictReader((p/'goyal_calibrated/heating.csv').open()))
s=list(csv.DictReader((p/'goyal_storage_final/storage.csv').open()))
rows=[]
for r in h:
 f=int(r['figure']);name=r['series'];status='model_comparison_only'
 if name=='solar_experimental':status='boundary_input_candidate' if f==6 else 'boundary_input_graph_text_conflict'
 if name=='water_experimental':status='experimental_calibration_candidate'
 rows.append([f,name,r['solar_time_h'],r['value'],r['unit'],status])
for r in s:
 f=int(r['figure']);status={9:'derived_error_only',13:'experimental_empty_pot_candidate',14:'ideal_heating_approximate',15:'experimental_caption_manual_bar_or_digitized_heat',16:'simulation_caption_only'}[f]
 rows.append([f,r['series'],r['x_time_h_or_mass_kg'],r['value'],r['unit'],status])
assert len(rows)==167
with (out/'classified_benchmark.csv').open('w') as a:
 w=csv.writer(a);w.writerow(['figure','series','time_h_or_mass_kg','value','unit','usage']);w.writerows(rows)
report={'source':'Goyal and Eswaramoorthy 2024, DOI 10.1016/j.solener.2023.112273','visual_review':{'5':'graph maximum near 890 W/m2 conflicts with narrative 820; retain graph values with flag','7':'cyan absorber curve black markers; theoretical','13':'caption experimental empty cooking pot; narrative terminology differs','14':'ideal time heating; approximate curve samples','15':'caption experimental; heat axis 0 to 400 kJ; manually read temperature bars','16':'caption simulation; time axis 20.0 to 20.5 h'},'remaining_blockers':['ambient temperature series not available in extracted data','Figure 5 conflict unresolved at source level','Figure 14 approximate sampling and Figure 15 bar readings not independently quantified','original model convection calibrated against experiment; no independent validation claim'],'release_for_independent_validation':False,'release_for_preliminary_model_comparison':True,'rows':len(rows)}
(out/'resolution.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
