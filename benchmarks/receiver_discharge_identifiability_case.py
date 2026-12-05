from pathlib import Path
import json
import pandas as pd
from solarcooklab.receiver_discharge_identifiability import characterize
from solarcooklab.figures import discharge_calibration_plot,discharge_identifiability_plot,figure_zip

def main():
    root=Path("results/receiver_discharge_identifiability")
    root.mkdir(parents=True,exist_ok=True)
    r=characterize()
    assert len(r["grid_rows"])==15 and len(r["transfer_rows"])==24
    (root/"report.json").write_text(json.dumps(r,indent=2,allow_nan=False))
    for key in ("grid_rows","jacobian_rows","transfer_rows"):
        pd.DataFrame(r[key]).to_csv(root/(key+".csv"),index=False)
    (root/"figures.zip").write_bytes(figure_zip({"calibration_transfer":discharge_calibration_plot(r),"singular_spectrum":discharge_identifiability_plot(r)}))
    print("DISCHARGE_IDENTIFIABILITY",len(r["cases"]),"unique simulations;",sum(c["summary"]["termination"]=="schedule_end" for c in r["cases"].values()),"completed;",
          "maximum energy residual",max(c["summary"]["max_abs_energy_residual_J"] for c in r["cases"].values()))
    print("SELECTIONS",json.dumps(r["selections"],allow_nan=False))

if __name__=="__main__":main()
