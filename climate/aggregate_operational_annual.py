import csv,glob,math,collections,statistics
files=glob.glob("annual_inputs/**/iringa_annual_*.csv",recursive=True)
assert len(files)==50,len(files)
rows=[r for p in files for r in csv.DictReader(open(p))]
assert len(rows)==18250
assert len({(r["candidate"],r["date"]) for r in rows})==18250
assert max(float(r["day_energy_residual_J"]) for r in rows)<10
assert max(float(r["night_energy_residual_J"]) for r in rows)<10
def write(path,rs):
    with open(path,"w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
write("annual_master.csv",sorted(rows,key=lambda r:(int(r["candidate"]),r["date"])))
def summarize(period):
    groups=collections.defaultdict(list)
    for r in rows: groups[(r["candidate"],period(r["date"]))].append(r)
    out=[]
    for (i,p),v in sorted(groups.items()):
        day=[float(r["day_min"]) for r in v if r["day_boiled"].lower()=="true"]
        night=[float(r["night_min"]) for r in v if r["night_boiled"].lower()=="true"]
        both=sum(r["day_boiled"].lower()=="true" and r["night_boiled"].lower()=="true" for r in v)
        out.append(dict(candidate=i,period=p,sample=v[0]["sample"],mass_kg=v[0]["mass_kg"],area_m2=v[0]["area_m2"],fday=v[0]["fday"],days=len(v),day_success=len(day),night_success=len(night),both_success=both,both_pct=100*both/len(v),mean_day_success_min=statistics.mean(day) if day else "",mean_night_success_min=statistics.mean(night) if night else "",mean_day_capped_min=(sum(day)+600*(len(v)-len(day)))/len(v),mean_night_capped_min=(sum(night)+600*(len(v)-len(night)))/len(v)))
    return out
overall=summarize(lambda d:"2021-2025")
assert len(overall)==10 and all(r["days"]==1825 for r in overall)
overall.sort(key=lambda r:(-r["both_pct"],r["mean_day_capped_min"]+r["mean_night_capped_min"]))
for i,r in enumerate(overall,1): r["rank"]=i;print(r)
write("annual_ranking.csv",overall)
write("annual_by_year.csv",summarize(lambda d:d[:4]))
write("annual_by_month.csv",summarize(lambda d:d[:7]))
write("annual_seasonal.csv",summarize(lambda d:("DJF","MAM","JJA","SON")[(int(d[5:7])%12)//3]))
print("ANNUAL AGGREGATION PASS",len(rows))
