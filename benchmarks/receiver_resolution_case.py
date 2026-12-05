from pathlib import Path
import json
import pandas as pd
from solarcooklab.receiver_resolution import audit
from solarcooklab.figures import receiver_phase_residual_plot, figure_zip

root = Path("results/receiver_resolution")
root.mkdir(parents=True, exist_ok=True)
r = audit()
(root/"report.json").write_text(json.dumps(r, indent=2, allow_nan=False))
for key in ("phase_rows", "residual_rows", "gradient_rows", "resolution_rows", "contact_rows", "contact_interactions"):
    pd.DataFrame(r[key]).to_csv(root/(key+".csv"), index=False)
(root/"figures.zip").write_bytes(figure_zip({name: receiver_phase_residual_plot(r, name) for name in ("potatoes", "rice")}))
print("RECEIVER_RESOLUTION="+json.dumps({k:v for k,v in r.items() if k not in ("cases","residual_rows","gradient_rows")}, allow_nan=False))
