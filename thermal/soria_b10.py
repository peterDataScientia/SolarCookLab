import fitz,json
from pathlib import Path
p=Path("thermal/data/Soria_Verdugo_2015.pdf")
d=fitz.open(p);out=Path("thermal/results/b10");out.mkdir(parents=True,exist_ok=True)
for i,page in enumerate(d):
 t=page.get_text();(out/f"page_{i+1:02}.txt").write_text(t)
 print(f"\n===== PAGE {i+1} =====\n{t}")
 if any(x in t.lower() for x in ("figure","fig.","table")):
  page.get_pixmap(matrix=fitz.Matrix(2,2)).save(out/f"page_{i+1:02}.png")
print(json.dumps({"pages":len(d),"status":"source extraction only; experimental validation requires verified curves and boundary conditions"}))
