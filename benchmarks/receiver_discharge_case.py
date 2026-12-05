from pathlib import Path
import json
import pandas as pd
from solarcooklab.receiver_discharge import audit
from solarcooklab.figures import receiver_discharge_plot,figure_zip

def main():
    root=Path("results/receiver_discharge")
    root.mkdir(parents=True,exist_ok=True)
    r=audit()
    (root/"report.json").write_text(json.dumps(r,indent=2,allow_nan=False))
    assert len(r["cases"])==20
    for key in ("summary_rows","paired_rows"):
        pd.DataFrame(r[key]).to_csv(root/(key+".csv"),index=False)
    (root/"figures.zip").write_bytes(figure_zip({name:receiver_discharge_plot(r,name) for name in ("potatoes","rice")}))
    print("RECEIVER_DISCHARGE="+json.dumps(r["summary_rows"],allow_nan=False))

if __name__=="__main__":main()
