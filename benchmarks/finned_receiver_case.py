from pathlib import Path
import json
import pandas as pd
from solarcooklab.finned_receiver import benchmark
from solarcooklab.figures import finned_receiver_plot,finned_receiver_field,figure_zip
root=Path("results/finned_receiver");root.mkdir(parents=True,exist_ok=True)
r=benchmark()
(root/"report.json").write_text(json.dumps(r,indent=2,allow_nan=False))
pd.DataFrame(r["convergence"]).to_csv(root/"convergence.csv",index=False)
plots={}
for name,c in r["cases"].items():
    pd.DataFrame(c["series"]).to_csv(root/f"{name}_prediction.csv",index=False)
    pd.DataFrame(c["matched"]).to_csv(root/f"{name}_matched.csv",index=False)
    plots[name+"_curves"]=finned_receiver_plot(c);plots[name+"_field"]=finned_receiver_field(c)
(root/"figures.zip").write_bytes(figure_zip(plots))
print("FINNED_RECEIVER="+json.dumps({"convergence":r["convergence"],"cases":{k:{"summary":v["summary"],"metrics":v["metrics"],"matched":v["matched"]} for k,v in r["cases"].items()}},allow_nan=False))
