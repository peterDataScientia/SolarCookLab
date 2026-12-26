import csv,json,urllib.request,urllib.parse,datetime as dt,time
from pathlib import Path
out=Path("thermal/results/climate");out.mkdir(parents=True,exist_ok=True)
params="ALLSKY_SFC_SW_DWN,T2M,WS2M,RH2M,ALLSKY_SFC_LW_DWN,ALLSKY_SFC_SW_DNI,ALLSKY_SFC_SW_DIFF".split(",")
rows=[]; audit=[]
for year in range(2025,2026):
    # December 2026 is incomplete; exclude future days and allow publication lag.
    cutoff=dt.date(2026,12,25) if year==2026 else dt.date(year,12,31)
    q=dict(parameters=",".join(params),community="RE",longitude=35.68888,latitude=-7.75962,start=f"{year}0101",end=cutoff.strftime("%Y%m%d"),format="JSON",**{"time-standard":"UTC"})
    url="https://power.larc.nasa.gov/api/temporal/hourly/point?"+urllib.parse.urlencode(q)
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url,timeout=180) as f: data=json.load(f)
            break
        except Exception:
            if attempt==3: raise
            time.sleep(10*(attempt+1))
    (out/f"{year}.json").write_text(json.dumps(data))
    p=data["properties"]["parameter"]
    start=dt.datetime(year,1,1);end=dt.datetime.combine(cutoff+dt.timedelta(days=1),dt.time())
    keys=[(start+dt.timedelta(hours=i)).strftime("%Y%m%d%H") for i in range(int((end-start).total_seconds()/3600))]
    missing={k:0 for k in params}
    for stamp in keys:
        t=dt.datetime.strptime(stamp,"%Y%m%d%H").replace(tzinfo=dt.timezone.utc)
        row={"utc":t.isoformat(),"eat":t.astimezone(dt.timezone(dt.timedelta(hours=3))).isoformat()}
        for k in params:
            v=p[k].get(stamp)
            if v is None or v==-999: missing[k]+=1;v=None
            row[k]=v
        rows.append(row)
    audit.append({"year":year,"expected_hours":len(keys),"missing":missing,"units":data.get("parameters"),"header":data.get("header"),"geometry":data.get("geometry"),"url":url})
    print(year,len(keys),missing,flush=True)
with (out/"hourly.csv").open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=["utc","eat"]+params);w.writeheader();w.writerows(rows)
(out/"audit.json").write_text(json.dumps(audit,indent=2))
print("TOTAL HOURS",len(rows))
assert len(rows)==8760
if any(any(a["missing"].values()) for a in audit): raise SystemExit("Missing data: review audit before simulation")

# Daily solar exposure using complete local days only; preserve native hourly units.
from collections import defaultdict
daily=defaultdict(list)
for row in rows: daily[row["eat"][:10]].append(row)
stats=[]
for day,rs in sorted(daily.items()):
    if len(rs)!=24: continue
    stats.append(dict(date=day,solar_hourly_sum=sum(r["ALLSKY_SFC_SW_DWN"] for r in rs),ambient_mean=sum(r["T2M"] for r in rs)/24,wind_mean=sum(r["WS2M"] for r in rs)/24))
with (out/"daily.csv").open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(stats[0]));w.writeheader();w.writerows(stats)
selected=[]
for month in range(1,13):
    s=sorted([r for r in stats if int(r["date"][5:7])==month],key=lambda r:r["solar_hourly_sum"])
    for q in (0.1,0.5,0.9):
        selected.append(dict(s[round(q*(len(s)-1))],quantile=q))
(out/"representative_days.json").write_text(json.dumps(selected,indent=2))
print("COMPLETE LOCAL DAYS",len(stats),"REPRESENTATIVE CASES",len(selected))
