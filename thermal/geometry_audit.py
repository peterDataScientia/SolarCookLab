import fitz,json,csv,hashlib,math
from pathlib import Path
p=Path("thermal/data/Goyal_2024.pdf")
assert hashlib.sha256(p.read_bytes()).hexdigest()=="08c41f6f9a6c52be009027c6e7501b5573316eb78c06c5b47b0b1107f536492f"
d=fitz.open(p)
out=Path("thermal/results/b07d2");out.mkdir(parents=True,exist_ok=True)
for i in (2,3,4):
 s=d[i].get_text(sort=True)
 (out/f"page_{i+1}.txt").write_text(s)
 d[i].get_pixmap(matrix=fitz.Matrix(2,2)).save(out/f"page_{i+1}.png")
 print("SOURCE PAGE",i+1,s)
rows=[]
def add(name,value,unit,basis):rows.append(dict(parameter=name,value=value,unit=unit,basis=basis))
add("outer footprint",.52**2,"m2","reported nominal dimensions")
add("inner footprint",.35**2,"m2","reported nominal dimensions")
add("glazing area",.44**2,"m2","reported nominal dimensions; exposed area not established")
add("sheet area",.50**2,"m2","reported nominal dimensions; effective exposed area unknown")
add("marble nominal volume",.21*.15*.05,"m3","figure dimension interpretation; inspect page image")
add("marble nominal mass",.21*.15*.05*2711,"kg","nominal volume times reported density")
add("marble reported mass",4.33,"kg","reported")
add("marble mass discrepancy",100*(.21*.15*.05*2711-4.33)/4.33,"%","relative to reported mass")
add("marble capacity",4.33*880,"J/K","reported mass and specific heat")
add("water capacity",1.5*4186,"J/K","reported water mass; assumed standard cp")
for label,r in [("literal radius",.14),("diameter interpretation",.07)]:
 add("two pot minimum side-by-side width "+label,4*r,"m","circular pots without clearance")
 add("two pot footprint "+label,2*math.pi*r*r,"m2","circular pots")
 add("two pot gross volume "+label,2*math.pi*r*r*.07,"m3","cylindrical approximation")
add("glass capacity",.44**2*.005*2500*750,"J/K","nominal geometry; assumed density and cp")
add("copper capacity",.35**2*.0004*8960*385,"J/K","flat base only; assumed density and cp")
for r in rows:print(r)
with (out/"geometry.csv").open("w") as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(out/"audit.json").write_text(json.dumps(dict(rows=rows,unresolved=["pot radius versus diameter","actual exposed glazing and absorber areas","sheet coverage and contact","pot wall thickness and mass","table heat capacity units","reflector dimensions and orientation"],scope="Consistency calculations using reported nominal dimensions and explicitly marked interpretations; source page images supplied for manual verification."),indent=2))
