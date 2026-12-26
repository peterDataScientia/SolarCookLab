import fitz,io,csv,json
import numpy as np
from PIL import Image,ImageDraw
from pathlib import Path
d=fitz.open("thermal/data/Soria_Verdugo_2015.pdf")
out=Path("thermal/results/b102");out.mkdir(parents=True,exist_ok=True)
# Axis bounds manually inspected on native embedded JPEGs.
specs=[
(2,0,2,"a","June23","irradiance",143,775,14,519,0,1000),
(2,0,2,"b","June23","ambient",946,1578,36,520,15,40),
(3,0,3,"a","June23","absorber",114,745,16,504,0,140),
(3,0,3,"b","June23","air",933,1565,16,504,0,140),
(3,0,3,"c","June23","wood",509,1140,652,1139,0,140),
(3,1,4,"a","June27","irradiance",146,778,17,523,0,1000),
(3,1,4,"b","June27","ambient",949,1581,39,523,20,35),
(4,0,5,"a","June27","absorber",113,740,16,501,0,100),
(4,0,5,"b","June27","air",924,1550,16,501,0,100),
(4,0,5,"c","June27","wood",510,1136,662,1149,0,100)]
# Displayed images may be scaled by viewer; coordinates above are native dimensions.
rows=[];audit=[]
for page,idx,fig,panel,day,var,x0,x1,y0,y1,v0,v1 in specs:
 im=Image.open(io.BytesIO(d.extract_image(d[page].get_images(full=True)[idx][0])["image"])).convert("RGB")
 gray=np.asarray(im.convert("L"));overlay=im.copy();draw=ImageDraw.Draw(overlay)
 assert x1<im.width and y1<im.height
 prev=None;pts=[]
 for x in range(x0+3,x1-2):
  lo=y0+3;hi=y1-2
  # Exclude panel letters, wood legend and axis ticks.
  if x>x1-65:lo=y0+65
  if panel=="c" and x<x0+355:lo=y0+105
  ys=np.where(gray[lo:hi,x]<65)[0]+lo
  if var=="irradiance" and len(ys)==0:ys=np.array([y1])
  if not len(ys):continue
  # Remove tick candidates near edges; darkest solid trace is primary.
  if prev is not None and len(ys)>1:
   near=ys[abs(ys-prev)<35]
   if len(near):ys=near
  y=float(np.median(ys));prev=y;pts.append((x,y))
 assert len(pts)>0
 xp,yp=np.array(pts).T
 times=np.arange(.25,24,.25)
 for t in times:
  x=x0+(x1-x0)*t/24
  j=int(np.argmin(abs(xp-x)))
  if abs(xp[j]-x)>4:continue
  y=yp[j];val=v0+(y1-y)/(y1-y0)*(v1-v0)
  rows.append(dict(day=day,figure=fig,panel=panel,variable=var,hour=t,value=val,unit="W/m2" if var=="irradiance" else "degC",pixel_x=float(xp[j]),pixel_y=float(y),source="raster_experimental_candidate"))
  draw.ellipse((xp[j]-3,y-3,xp[j]+3,y+3),fill="red")
 draw.rectangle((x0,y0,x1,y1),outline="blue",width=2)
 overlay.save(out/f"fig{fig}{panel}_overlay.png")
 vals=[r["value"] for r in rows if r["figure"]==fig and r["panel"]==panel]
 audit.append(dict(figure=fig,panel=panel,variable=var,points=len(vals),minimum=min(vals),maximum=max(vals),axis_units_per_pixel=(v1-v0)/(y1-y0)))
with (out/"experimental_candidates.csv").open("w") as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
report=dict(scope="Candidate raster extraction; manual overlay review required, especially overlapping curves, axis baseline, sharp cloud fluctuations and axis calibration. No endpoint extrapolation.",rows=len(rows),panels=audit)
(out/"audit.json").write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
