from pathlib import Path
import json
import pandas as pd
from solarcooklab.receiver_design import screen
from solarcooklab.figures import receiver_design_plot,figure_zip

root=Path("results/receiver_design")
root.mkdir(parents=True,exist_ok=True)
prior=Path("results/receiver_geometry/report.json")
r=screen(previous=json.loads(prior.read_text())["cases"] if prior.exists() else None)
(root/"report.json").write_text(json.dumps(r,indent=2,allow_nan=False))
for key in ("candidate_rows","scenario_rows","refinement_rows"):
    pd.DataFrame(r[key]).to_csv(root/(key+".csv"),index=False)
(root/"figures.zip").write_bytes(figure_zip({"pareto_projection":receiver_design_plot(r)}))
print("RECEIVER_DESIGN="+json.dumps(r,allow_nan=False))
