from pathlib import Path
import json
import pandas as pd
from solarcooklab.folaranmi import calibrate_and_check
from solarcooklab.figures import reconstruction_plot,figure_zip
root=Path("results/folaranmi");root.mkdir(parents=True,exist_ok=True)
r=calibrate_and_check();plots={}
(root/"report.json").write_text(json.dumps(r,indent=2,allow_nan=False))
pd.DataFrame(r["grid"]).to_csv(root/"fit_grid.csv",index=False)
for key in ("uncalibrated_train","uncalibrated_test","calibrated_train","held_out_test","no_load_transfer"):
    c=r[key]
    pd.DataFrame(c["series"]).to_csv(root/f"{key}_prediction.csv",index=False)
    pd.DataFrame(c["report"]["rows"]).to_csv(root/f"{key}_matched.csv",index=False)
    (root/f"{key}_project.json").write_text(json.dumps(c["project"],indent=2,allow_nan=False))
    plots[key]=reconstruction_plot(c)
(root/"figures.zip").write_bytes(figure_zip(plots))
print("FOLARANMI_BENCHMARK="+json.dumps({"factor":r["factor"],"fit_rmse_C":r["fit_rmse_C"],"factor_at_search_boundary":r["factor_at_search_boundary"],
    "cases":{k:{"report":r[k]["report"],"summary":r[k]["summary"]} for k in plots}},allow_nan=False))
