from pathlib import Path
import json
import pandas as pd
from solarcooklab.receiver_forward import audit
from solarcooklab.figures import receiver_forward_plot,figure_zip

def main():
    root=Path("results/receiver_forward")
    root.mkdir(parents=True,exist_ok=True)
    r=audit(workers=2)
    (root/"report.json").write_text(json.dumps(r,indent=2,allow_nan=False))
    for key in ("summary_rows","scenario_rows","mesh_rows"):
        pd.DataFrame(r[key]).to_csv(root/(key+".csv"),index=False)
    (root/"figures.zip").write_bytes(figure_zip({"forward_storage":receiver_forward_plot(r)}))
    print("RECEIVER_FORWARD="+json.dumps({k:v for k,v in r.items() if k!="cases"},allow_nan=False))

if __name__=="__main__":
    main()
