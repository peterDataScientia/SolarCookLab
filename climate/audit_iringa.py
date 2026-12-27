"""Audit hourly POWER data and construct energy-preserving hourly forcing."""
import csv, math, json
from datetime import datetime,timedelta
from pathlib import Path
from collections import defaultdict
P=Path(__file__).resolve().parent/"iringa"
def audit():
    with (P/"hourly_2021_2025.csv").open() as f: rows=list(csv.DictReader(f))
    assert len(rows)==43824
    monthly=defaultdict(list); daily=defaultdict(list); previous=None
    for r in rows:
        t=datetime.fromisoformat(r["utc"]); local=datetime.fromisoformat(r["eat"])
        assert local==t+timedelta(hours=3)
        assert previous is None or t-previous==timedelta(hours=1)
        previous=t
        I,T,W=[float(r[k]) for k in ("ALLSKY_SFC_SW_DWN","T2M","WS2M")]
        assert all(map(math.isfinite,(I,T,W))) and r["missing_flag"]=="0"
        assert 0<=I<=1500 and -30<=T<=60 and 0<=W<=60,(t,I,T,W)
        monthly[local.strftime("%Y-%m")].append((I,T,W))
        daily[local.date()].append((I,T,W))
    complete={d:v for d,v in daily.items() if len(v)==24}
    with (P/"daily_summary.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["date_EAT","solar_kWh_m2","mean_T_C","mean_wind_m_s"])
        for d,v in sorted(complete.items()):
            w.writerow([d,sum(x[0] for x in v)/1000,sum(x[1] for x in v)/24,sum(x[2] for x in v)/24])
    with (P/"monthly_summary.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["month_EAT","complete_days","mean_daily_solar_kWh_m2","mean_T_C","mean_wind_m_s"])
        for month in sorted(monthly):
            v=[x for d,a in complete.items() if d.strftime("%Y-%m")==month for x in a]
            if v: w.writerow([month,len(v)//24,sum(x[0] for x in v)/1000/(len(v)/24),sum(x[1] for x in v)/len(v),sum(x[2] for x in v)/len(v)])
    print("AUDIT PASS",len(rows),"complete EAT days",len(complete),"partial days excluded",len(daily)-len(complete))
    for i,k in enumerate(("solar","temperature","wind")):
        v=[x[i] for a in daily.values() for x in a];print(k,min(v),max(v))
    return rows

def forcing(rows,date,start_hour=7,duration_hours=10):
    """Piecewise constant hourly mean; assumes timestamp labels interval start.
    Timestamp convention must be independently verified before production use."""
    start=datetime.fromisoformat(date)+timedelta(hours=start_hour)
    lookup={datetime.fromisoformat(r["eat"]):r for r in rows}
    vals=[lookup[start+timedelta(hours=i)] for i in range(duration_hours)]
    def weather(t):
        i=min(duration_hours-1,max(0,int(t//3600)))
        r=vals[i]
        return float(r["ALLSKY_SFC_SW_DWN"]),float(r["T2M"])
    return weather
if __name__=="__main__": audit()
