from pathlib import Path
import json
import pandas as pd
from solarcooklab.external_reference import epa_audit,salt_audit
from solarcooklab.figures import epa_reference_plot,salt_reference_plot,figure_zip
root=Path("results/external_reference");root.mkdir(parents=True,exist_ok=True)
epa=epa_audit();salt=salt_audit()
(root/"report.json").write_text(json.dumps({"epa":epa,"salt":salt},indent=2,allow_nan=False))
plots={"epa":epa_reference_plot(epa)}
for name,c in epa["cases"].items(): pd.DataFrame(c["rows"]).to_csv(root/f"epa_{name}.csv",index=False)
for name,c in salt["cases"].items():
    for phase in ("charge","cook"):
        pd.DataFrame(c[phase]).to_csv(root/f"salt_{name}_{phase}.csv",index=False)
        plots[f"salt_{name}_{phase}"]=salt_reference_plot(c,phase)
(root/"figures.zip").write_bytes(figure_zip(plots))
print("EXTERNAL_REFERENCE="+json.dumps({"epa":{n:{k:v for k,v in c.items() if k!="rows"} for n,c in epa["cases"].items()},"salt":{n:{k:v for k,v in c.items() if k not in ("charge","cook")} for n,c in salt["cases"].items()}},allow_nan=False))
