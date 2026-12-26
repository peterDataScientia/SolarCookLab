import fitz,csv,statistics,hashlib
from pathlib import Path
p=Path('thermal/data/Goyal_2024.pdf')
assert hashlib.sha256(p.read_bytes()).hexdigest()=='08c41f6f9a6c52be009027c6e7501b5573316eb78c06c5b47b0b1107f536492f'
d=fitz.open(p);out=Path('thermal/results/goyal_storage_final');out.mkdir(parents=True,exist_ok=True)
rows=[]
def add(f,s,x,y,u,provenance):
 rows.append([f,s,x,round(y,2),u,provenance])
def markers(pg,col,n,xlo,xhi,ylo,yhi):
 pts=[]
 for a in d[pg].get_drawings():
  r=a['rect'];x=(r.x0+r.x1)/2;y=(r.y0+r.y1)/2
  if a['fill'] and max(abs(i-j) for i,j in zip(a['fill'],col))<.004 and len(a['items'])==n and 4<r.width<7 and abs(r.width-r.height)<.05 and xlo<x<xhi and ylo<y<yhi:pts.append((x,y))
 return sorted(pts)
for s,c in [('without_sheet',(.929,.49,.192)),('with_sheet',(.647,.647,.647))]:
 pts=markers(8,c,12,197,434,320,470);assert len(pts)==6
 for k,(x,y) in enumerate(pts):add(9,s,10+.5*k,(368.795-y)/16.25,'percent','published relative error')
for s,c,n in [('without_sheet',(1,0,0),3),('with_sheet',(0,.125,.376),4)]:
 pts=[(x,y) for x,y in markers(12,c,n,182,447,135,250) if min(abs(x-(182.991+k*(446.098-182.991)/12)) for k in range(13))<.15];assert len(pts)==13,(s,pts)
 for k,(x,y) in enumerate(pts):add(13,s,14+.5*k,320+(272.784-y)/5.64,'K','experimental empty pot per caption')
for m,col,end in [(1,(1,.753,0),410),(2,(0,0,0),407),(3,(0,.69,.941),404),(4,(1,0,0),395),(5,(.439,.188,.627),389)]:
 a=[a for a in d[12].get_drawings() if a['fill'] and max(abs(i-j) for i,j in zip(a['fill'],col))<.004 and 90<a['rect'].x0<94 and a['rect'].width>150];assert len(a)==1
 pts=[q for item in a[0]['items'] for q in item[1:] if isinstance(q,fitz.Point)]
 for k in range(6):
  x=92.8+31.15*k
  nearest=sorted(pts,key=lambda q:abs(q.x-x))[:4]
  val=300+(446.622-statistics.median(q.y for q in nearest))/0.837
  if k==5:val=end
  add(14,f'marble_{m}kg',13+.5*k,val,'K','curve approximate; final point printed label')
for m,(mx,late) in enumerate(zip([410,407,404,395,389],[397,396,391,381,375]),1):
 add(15,'maximum_temperature',m,mx,'K','bar reading approximate')
 add(15,'temperature_at_20h',m,late,'K','printed label')
pts=markers(13,(1,1,0),1,197,397,70,180);assert len(pts)==5
for k,(x,y) in enumerate(pts):add(15,'available_heat',k+1,(206.483-y)/.34524,'kJ','secondary axis digitized')
for s,c in [('marble',(1,1,0)),('cooking_load',(0,0,0))]:
 pts=markers(13,c,4,204,435,340,435);assert len(pts)==6
 for k,(x,y) in enumerate(pts):add(16,s,20+.1*k,270+(474.994-y)/1.3897,'K','simulation per caption')
assert len(rows)==95,len(rows)
with (out/'storage.csv').open('w') as h:
 w=csv.writer(h);w.writerow(['figure','series','x_time_h_or_mass_kg','value','unit','provenance']);w.writerows(rows)
for r in rows:print(r)
print('ROWS',len(rows))
