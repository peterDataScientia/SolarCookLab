import fitz,json,collections
from pathlib import Path
d=fitz.open("thermal/data/Soria_Verdugo_2015.pdf")
out=Path("thermal/results/b101");out.mkdir(parents=True,exist_ok=True)
for i in (2,3,4):
 p=d[i];paths=p.get_drawings()
 groups=collections.Counter((str(x["color"]),str(x["fill"]),x["type"]) for x in paths)
 print("PAGE",i+1,"SIZE",p.rect,"PATHS",len(paths),"GROUPS",groups)
 data=[]
 for x in paths:
  data.append(dict(color=x["color"],fill=x["fill"],type=x["type"],rect=list(x["rect"]),width=x["width"],items=[str(y) for y in x["items"]]))
 (out/f"page_{i+1}_vectors.json").write_text(json.dumps(data))
 (out/f"page_{i+1}_words.json").write_text(json.dumps(p.get_text("words")))
 p.get_pixmap(matrix=fitz.Matrix(3,3)).save(out/f"page_{i+1}.png")
 for x in sorted(paths,key=lambda x:len(x["items"]),reverse=True)[:25]:
  print("PATH",len(x["items"]),x["color"],x["fill"],list(x["rect"]))
print("Vector inventory only; no calibrated experimental points yet.")
