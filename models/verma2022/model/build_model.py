from solar_box_model import SolarBoxCookerModel
from dataclasses import asdict
import json, joblib, pickle
from pathlib import Path
p=Path(__file__).parent
m=SolarBoxCookerModel()
joblib.dump(m,p/'Verma2022.joblib')
with (p/'Verma2022.pkl').open('wb') as f: pickle.dump(m,f)
(p/'Verma2022.json').write_text(json.dumps(asdict(m),indent=2))
