import csv,json,urllib.request,urllib.parse,time
from pathlib import Path
from datetime import datetime,timedelta
out=Path("climate/iringa");out.mkdir(parents=True,exist_ok=True)
params=["ALLSKY_SFC_SW_DWN","T2M","WS2M"]
rows=[]
for year in range(2021,2026):
    q=dict(parameters=",".join(params),community="RE",longitude=35.69,latitude=-7.77,start=f"{year}0101",end=f"{year}1231",format="JSON",**{"time-standard":"UTC"})
    url="https://power.larc.nasa.gov/api/temporal/hourly/point?"+urllib.parse.urlencode(q)
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url,timeout=180) as f: data=json.load(f)
            break
        except Exception:
            if attempt==2: raise
            time.sleep(15)
    (out/f"NASA_POWER_{year}.json").write_text(json.dumps(data))
    print(year,data.get("parameters"),data.get("header"),flush=True)
    p=data["properties"]["parameter"]
    expected=(datetime(year+1,1,1)-datetime(year,1,1)).days*24
    assert all(len(p[k])==expected for k in params)
    for t in sorted(p[params[0]]):
        utc=datetime.strptime(t,"%Y%m%d%H")
        values=[p[k][t] for k in params]
        rows.append([utc.isoformat(),(utc+timedelta(hours=3)).isoformat(),*values,int(any(v<=-999 for v in values))])
with (out/"hourly_2021_2025.csv").open("w",newline="") as f:
    w=csv.writer(f);w.writerow(["utc","eat",*params,"missing_flag"]);w.writerows(rows)
print("TOTAL",len(rows),"MISSING",sum(r[-1] for r in rows))
assert len(rows)==43824
