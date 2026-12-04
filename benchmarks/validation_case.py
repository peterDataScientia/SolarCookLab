"""Published reference observations and software-only regression checks."""
from pathlib import Path
import json
import pandas as pd
from solarcooklab.reference_data import DATA,reference_case
from solarcooklab.performance import water_delivery
from solarcooklab.figures import validation_plot,figure_zip
root=Path("results/validation");root.mkdir(parents=True,exist_ok=True)
summary={}
for day in DATA:
    case=reference_case(day);df=pd.DataFrame(case["rows"])
    df.to_csv(root/f"Folaranmi-{day}.csv",index=False)
    # Observed water sensible energy/power, not 10-min standardized cooking power.
    metric=water_delivery(df.time_s,df.water_C,case["water_mass_kg"])
    summary[day]={"case":case,"observed_delivery":metric}
(root/"reference_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False))
print("VALIDATION_REFERENCE="+json.dumps({day:{"observations":len(x["case"]["rows"]),"mean_signed_water_power_W":x["observed_delivery"]["mean_signed_power_W"],"net_water_energy_J":x["observed_delivery"]["net_water_energy_J"]} for day,x in summary.items()},allow_nan=False))
