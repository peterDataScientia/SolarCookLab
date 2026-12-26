import json,csv,urllib.request,urllib.parse
from pathlib import Path
out=Path("thermal/results/b07b");out.mkdir(parents=True,exist_ok=True)
params=["T2M","WS2M","ALLSKY_SFC_SW_DWN","ALLSKY_SFC_LW_DWN","RH2M"]
q=dict(parameters=",".join(params),community="RE",longitude=74.9541,latitude=32.9418,start="20221104",end="20221105",format="JSON",**{"time-standard":"UTC"})
url="https://power.larc.nasa.gov/api/temporal/hourly/point?"+urllib.parse.urlencode(q)
with urllib.request.urlopen(url,timeout=180) as f:d=json.load(f)
(out/"raw.json").write_text(json.dumps(d,indent=2))
p=d["properties"]["parameter"]
keys=sorted(p["T2M"])
assert len(keys)==48
rows=[dict(utc=k,**{v:p[v][k] for v in params}) for k in keys]
assert all(r[v]!=-999 and r[v] is not None for r in rows for v in params)
with (out/"weather.csv").open("w") as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
report=dict(source=url,units=d.get("parameters"),geometry=d.get("geometry"),hours=len(rows),ranges={v:[min(r[v] for r in rows),max(r[v] for r in rows)] for v in params},scope="NASA POWER gridded historical estimates, not original experimental observations. UTC retained; solar time alignment and irradiance discrepancy must be audited before coupling.")
(out/"audit.json").write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
