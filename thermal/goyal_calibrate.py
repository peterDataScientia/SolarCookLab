import fitz,csv,hashlib,json
from pathlib import Path
p=Path('thermal/data/Goyal_2024.pdf')
out=Path('thermal/results/goyal_calibrated');out.mkdir(parents=True,exist_ok=True)
sha=hashlib.sha256(p.read_bytes()).hexdigest()
assert sha=='08c41f6f9a6c52be009027c6e7501b5573316eb78c06c5b47b0b1107f536492f'
d=fitz.open(p)
# Axis baselines from vector rectangles; tick spacing from visible tick labels.
# figure,page,x first,x last,y baseline,baseline value,points per unit,y bounds
specs=[(5,6,91.94,262.12,705.177,0,.0957,615,645),(6,7,192.74,432.16,269.433,0,.1671,110,155),(7,7,200.82,434.87,548.064,300,1.437,370,541),(8,8,198.95,435.05,235.203,300,1.566,112,228)]
rows=[]
for f,pg,x0,x1,y0,v0,scale,lo,hi in specs:
    series=[('solar_theoretical',(0.93,.49,.19),4),('solar_experimental',(0,0,0),4)] if f<7 else [('water_theoretical',(1,0,0),1),('water_experimental',(0,.125,.376),1),('marble_theoretical',(.329,.51,.208),4),('absorber_theoretical',(0,0,0),4)]
    for name,col,n in series:
        pts=[]
        for a in d[pg].get_drawings():
            r=a['rect'];c=a['fill'];x=(r.x0+r.x1)/2;y=(r.y0+r.y1)/2
            if c and len(a['items'])==n and 2<r.width<7 and abs(r.width-r.height)<.05 and max(abs(i-j) for i,j in zip(c,col))<.012 and lo<y<hi and min(abs(x-(x0+k*(x1-x0)/5)) for k in range(6))<.2:
                pts.append((x,y))
        pts.sort()
        assert len(pts)==6,(f,name,pts)
        for k,(x,y) in enumerate(pts):
            t=10+(x-x0)*2.5/(x1-x0)
            assert abs(t-(10+.5*k))<.005
            rows.append([f,pg+1,name,10+.5*k,round(v0+(y0-y)/scale,2),'W/m2' if f<7 else 'K',x,y])
with (out/'heating.csv').open('w') as h:
    w=csv.writer(h);w.writerow(['figure','page','series','solar_time_h','value','unit','pdf_x','pdf_y']);w.writerows(rows)
assert len(rows)==72
for r in rows: print(r[:6])
(out/'audit.json').write_text(json.dumps({'source_sha256':sha,'rows':len(rows),'calibration':specs,'method':'marker centers; approximate tick spacing from vector glyph positions; no fitted curves','limitations':'digitized values, not original measurements; axis precision and text agreement require further audit; figures 9 and 13-16 pending'},indent=2))
