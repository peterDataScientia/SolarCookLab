import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
p=Path("climate/results/annual"); o=p/"analysis";o.mkdir(exist_ok=True)
a=pd.read_csv(p/"annual_master.csv"); c=pd.read_csv("climate/iringa/daily_summary.csv")
v=a[a.candidate==2].merge(c,left_on="date",right_on="date_EAT",validate="one_to_one")
assert len(v)==1825
v["success"]=v.day_boiled & v.night_boiled
fail=v[~v.success];assert len(fail)==70
fail.to_csv(o/"failed_days.csv",index=False)
s=v.groupby("success")[["solar_kWh_m2","mean_T_C","mean_wind_m_s"]].agg(["count","mean","median","min","max"])
s.to_csv(o/"weather_comparison.csv");print(s.to_string())
v["month"]=pd.to_datetime(v.date).dt.month
m=v.groupby("month").success.agg(["count","sum","mean"]);m.to_csv(o/"monthly_pooled.csv");print(m.to_string())
for name,x,y in [("year","period","both_pct"),("seasonal","period","both_pct")]:
    d=pd.read_csv(p/("annual_by_year.csv" if name=="year" else "annual_seasonal.csv"));d=d[d.candidate==2]
    if name=="seasonal": d=d.set_index("period").loc[["DJF","MAM","JJA","SON"]].reset_index()
    fig,ax=plt.subplots(figsize=(6,3.6));ax.bar(d[x].astype(str),d[y]);ax.set_ylim(0,105);ax.set_ylabel("Combined reliability (%)");ax.set_xlabel("Year" if name=="year" else "Season");ax.bar_label(ax.containers[0],fmt="%.2f",padding=3);fig.tight_layout()
    for ext in ["svg","pdf","png"]:fig.savefig(o/f"reliability_{name}.{ext}",dpi=600)
    plt.close(fig)
print("ANALYSIS PASS",len(v),len(fail))
