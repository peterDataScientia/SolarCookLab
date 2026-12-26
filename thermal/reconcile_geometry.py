import csv,json,math,hashlib
from pathlib import Path
import fitz
p=Path("thermal/data/Goyal_2024.pdf")
assert hashlib.sha256(p.read_bytes()).hexdigest()=="08c41f6f9a6c52be009027c6e7501b5573316eb78c06c5b47b0b1107f536492f"
out=Path("thermal/results/b07d2r");out.mkdir(parents=True,exist_ok=True)
d=fitz.open(p)
for i in (2,3,4):
 (out/f"source_{i+1}.txt").write_text(d[i].get_text())
 d[i].get_pixmap(matrix=fitz.Matrix(2,2)).save(out/f"source_{i+1}.png")
rows=[]
def add(key,value,unit,status,basis):rows.append(dict(key=key,value=value,unit=unit,status=status,basis=basis))
add("inner_width",.35,"m","reported","nominal internal dimension")
add("inner_length",.35,"m","reported","nominal internal dimension")
add("inner_height",.10,"m","reported","nominal internal dimension")
add("marble_mass",4.33,"kg","reported","mass governs thermal capacity")
add("marble_density",2711,"kg/m3","reported","material density")
add("marble_cp",880,"J/kg/K","reported","material cp")
add("marble_k",2.94,"W/m/K","reported","material conductivity")
add("marble_nominal_thickness",.05,"m","provisional","figure interpretation")
add("marble_effective_area",4.33/(2711*.05),"m2","derived_conditional","mass consistent slab; not measured area")
add("marble_capacity",4.33*880,"J/K","derived","mass times cp")
add("water_mass",1.5,"kg","reported","total two pots")
add("water_cp",4186,"J/kg/K","assumed","constant reference property")
add("water_capacity",1.5*4186,"J/K","derived_conditional","mass times assumed cp")
add("pot_radius_literal",.14,"m","reported_inconsistent","two pots cannot fit side by side")
add("pot_radius_alternative",.07,"m","provisional","diameter interpretation; not confirmed")
add("pot_height",.07,"m","reported","nominal")
add("pot_mass",None,"kg","unresolved","required for explicit pot node")
add("glazing_nominal_area",.44**2,"m2","derived","nominal full area")
add("glazing_exposed_area",None,"m2","unresolved","clear aperture not established")
add("absorber_base_area",.35**2,"m2","derived_conditional","flat internal footprint only")
add("absorber_total_area",None,"m2","unresolved","sidewall coverage not established")
add("sheet_nominal_area",.5**2,"m2","derived","nominal sheet area")
add("sheet_contact_area",None,"m2","unresolved","arrangement II contact unknown")
add("solar_concentration_reported",2,"1","reported","equation 4; application to measured irradiance unresolved")
add("solar_effective_multiplier",None,"1","unresolved","avoid double counting")
add("glass_transmittance",.75,"1","reported","nominal optical parameter")
add("absorber_absorptivity",.82,"1","reported","nominal optical parameter")
add("ambient_series_original",None,"K","unresolved","NASA reconstruction is not original measurement")
assert abs(2711*.05*(4.33/(2711*.05))-4.33)<1e-12
assert 4*.14>.35 and 4*.07<=.35
# Check joint rectangular storage and two circular pots under alternative interpretation.
# Example layout: marble occupies x=0..0.21,y=0..0.15; pots occupy y=0.16..0.30.
r=.07; centers=[(.075,.23),(.225,.23)]
assert all(r<=x<=.35-r and r<=y<=.35-r for x,y in centers)
assert math.dist(*centers)>=2*r
assert all(y-r>=.15 for x,y in centers)
with (out/"parameter_registry.csv").open("w") as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
blockers=[r["key"] for r in rows if r["status"] in ("unresolved","reported_inconsistent","provisional")]
report=dict(numerical_consistency="PASS",physical_readiness="BLOCKED",blockers=blockers,conditional_layout="Feasible example only; not actual experimental layout",scope="No source figure visual confirmation or solver modification. Registry separates reported, assumed, conditional and unresolved values.")
(out/"reconciliation.json").write_text(json.dumps(report,indent=2))
print(json.dumps(report,indent=2))
