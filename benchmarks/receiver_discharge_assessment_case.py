from pathlib import Path
import json
import pandas as pd
from solarcooklab.receiver_discharge_assessment import audit,MODES
from solarcooklab.figures import receiver_discharge_assessment_plot,figure_zip

def main():
    root=Path("results/receiver_discharge_assessment")
    root.mkdir(parents=True,exist_ok=True)
    r=audit()
    assert len(r["cases"])==44
    (root/"report.json").write_text(json.dumps(r,indent=2,allow_nan=False))
    for key in ("summary_rows","residual_rows","phase_rows","sensitivity_rows","initialization_rows","mesh_rows"):
        pd.DataFrame(r[key]).to_csv(root/(key+".csv"),index=False)
    (root/"figures.zip").write_bytes(figure_zip({name+"_"+mode:receiver_discharge_assessment_plot(r,name,mode) for name in ("potatoes","rice") for mode in MODES}))
    print("DISCHARGE_ASSESSMENT",len(r["cases"]),"cases;",sum(c["summary"]["termination"]=="schedule_end" for c in r["cases"].values()),"completed;",
          "maximum energy residual",max(c["summary"]["max_abs_energy_residual_J"] for c in r["cases"].values()))

if __name__=="__main__":main()
