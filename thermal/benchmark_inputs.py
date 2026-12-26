import fitz,csv,json,re
from pathlib import Path
p=Path("thermal/data/Goyal_2024.pdf")
d=fitz.open(p)
out=Path("thermal/results/b07");out.mkdir(parents=True,exist_ok=True)
terms=r"ambient|convection|emissivity|absorptivity|transmittance|concentration ratio|specific heat|marble|initial temperature|thermal conductivity|insulation"
evidence=[]
for i,page in enumerate(d):
    lines=page.get_text().splitlines()
    for j,line in enumerate(lines):
        if re.search(terms,line,re.I):
            evidence.append(dict(page=i+1,text=" ".join(lines[max(0,j-2):j+3])))
(out/"source_evidence.json").write_text(json.dumps(evidence,indent=2))
rows=list(csv.DictReader(open("thermal/results/goyal_calibrated/heating.csv")))
for f in [5,6,7,8]:
    print("FIGURE",f)
    for r in rows:
        if int(r["figure"])==f and "experimental" in r["series"]:print(r["series"],r["solar_time_h"],r["value"],r["unit"])
for e in evidence:
    if e["page"] in [3,4,5,6] or re.search("ambient temperature",e["text"],re.I):print(e)
print("INPUT AUDIT ONLY: no inferred ambient series or fitted coefficients silently substituted.")
