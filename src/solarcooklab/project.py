"""Portable scientific projects with sequential thermal stages."""
import json
from dataclasses import asdict, replace
from math import isfinite
import numpy as np
from .geometry import BoxDesign
from .materials import custom_material, selected_records
from .thermal import ThermalInputs,simulate,solar_profile,MODEL_VERSION

from .storage import StorageSpec
from .cover import CoverSpec

SCHEMA_VERSION=1

def _strict_json(text):
    def pairs(items):
        result={}
        for k,v in items:
            if k in result: raise ValueError(f"Duplicate JSON key: {k}")
            result[k]=v
        return result
    def reject(value): raise ValueError(f"Nonfinite JSON: {value}")
    return json.loads(text,object_pairs_hook=pairs,parse_constant=reject)

def template():
    return {"schema_version":1,"name":"Example day/night project",
            "design":asdict(BoxDesign()),"materials":{"insulation":"Mineral wool",
            "absorber":"Black-coated aluminium","glass":"Soda-lime glass","reflector":"Polished aluminium"},
            "thermal_inputs":asdict(ThermalInputs(water_kg=0)),
            "stages":[{"name":"Daytime heating (empty cooker)","profile":{"time_s":[0,3600,7200],
            "aperture_W":[250,280,220],"ambient_C":[25,28,27],"wind_m_s":[1,2,1]},
            "profile_source":"Illustrative synthetic aperture power, not measurements"},
            {"name":"Evening cooling (empty cooker)","profile":{"time_s":[0,3600,7200],
            "aperture_W":[0,0,0],"ambient_C":[23,20,18],"wind_m_s":[1,1,1]},
            "profile_source":"Illustrative synthetic nighttime conditions"}]}

def _keys(obj,required,optional=()):
    if not isinstance(obj,dict) or not set(required)<=set(obj) or set(obj)-set(required)-set(optional):
        raise ValueError(f"Expected fields {required}; optional {optional}")

def _selection(data):
    return {k:custom_material(k,v) if isinstance(v,dict) else v for k,v in data.items()}

def load_project(raw):
    data=_strict_json(raw) if isinstance(raw,(str,bytes)) else _strict_json(json.dumps(raw,allow_nan=False))
    _keys(data,("schema_version","name","design","materials","thermal_inputs","stages"),("storage","cover"))
    if type(data["schema_version"]) is not int or data["schema_version"]!=SCHEMA_VERSION:
        raise ValueError("Unsupported project schema")
    if not isinstance(data["name"],str) or not data["name"].strip():
        raise ValueError("Project name required")
    if not isinstance(data["materials"],dict): raise ValueError("Materials must be an object")
    design=BoxDesign(**data["design"])
    selected_records(_selection(data["materials"]))
    storage=StorageSpec(**data["storage"]) if data.get("storage") is not None else None
    if storage is not None: storage.validate_design(design)
    cover=CoverSpec(**data["cover"]) if data.get("cover") is not None else None
    inputs=ThermalInputs(**data["thermal_inputs"])
    if not isinstance(data["stages"],list) or not 1<=len(data["stages"])<=24:
        raise ValueError("Project requires 1–24 stages")
    if inputs.evaporation_enabled and len(data["stages"])!=1:
        raise ValueError("Evaporation continuation currently supports single-stage projects only")
    total=0.
    for stage in data["stages"]:
        _keys(stage,("name","profile","profile_source"),("thermal_overrides","initial_temperatures_C","cover_on"))
        if not all(isinstance(stage[k],str) and stage[k].strip() for k in ("name","profile_source")):
            raise ValueError("Stage name and provenance required")
        pr=stage["profile"]
        _keys(pr,("time_s","aperture_W","ambient_C","wind_m_s"))
        arrays={k:np.asarray(v,dtype=float) for k,v in pr.items()}
        t=arrays["time_s"]
        if t.ndim!=1 or not 2<=len(t)<=1441 or any(x.shape!=t.shape or not np.isfinite(x).all() for x in arrays.values()):
            raise ValueError("Profiles must have 2–1441 finite paired rows")
        if t[0]!=0 or np.any(np.diff(t)<=0) or t[-1]>86400 or np.min(np.diff(t))<10:
            raise ValueError("Stage time starts at zero; intervals >=10 s; duration <=24 h")
        if np.any(arrays["aperture_W"]<0) or np.any((arrays["ambient_C"]< -50)|(arrays["ambient_C"]>80)) or np.any((arrays["wind_m_s"]<0)|(arrays["wind_m_s"]>100)):
            raise ValueError("Invalid boundary profile")
        cover_on=stage.get("cover_on",False)
        if type(cover_on) is not bool: raise ValueError("cover_on must be Boolean")
        if cover_on and (cover is None or np.any(arrays["aperture_W"]>0)):
            raise ValueError("Cover requires a project cover specification and zero aperture power")
        total+=t[-1]
        overrides=stage.get("thermal_overrides",{})
        _keys(overrides,(),("water_kg","boiling_C","initial_C"))
        replace(inputs,**overrides)
        init=stage.get("initial_temperatures_C",{})
        if not isinstance(init,dict) or any(k not in (("glass","absorber","air","insulation","pot","water","outer_glass")+(storage.names if storage else ())+(("cover",) if cover_on else ())) or isinstance(v,bool) or not isinstance(v,(int,float)) or not isfinite(v) or not -50<=v<=300 for k,v in init.items()):
            raise ValueError("Invalid initial temperatures")
    if total>7*86400: raise ValueError("Maximum project horizon is 7 days")
    data["design"]=asdict(design)
    data["thermal_inputs"]=asdict(inputs)
    return data

def dumps_project(project):
    return json.dumps(load_project(project),indent=2,allow_nan=False)+"\n"

def run_project(project):
    """Preserve shared node temperatures; each stage owns its energy ledger."""
    p=load_project(project)
    design=BoxDesign(**p["design"])
    selection=_selection(p["materials"])
    base=ThermalInputs(**p["thermal_inputs"])
    storage=StorageSpec(**p["storage"]) if p.get("storage") is not None else None
    cover=CoverSpec(**p["cover"]) if p.get("cover") is not None else None
    results=[]; previous=None; elapsed=0.
    for index,stage in enumerate(p["stages"]):
        inputs=replace(base,**stage.get("thermal_overrides",{}))
        names={"glass","absorber","air","insulation"}
        if design.glazing_layers==2: names.add("outer_glass")
        if storage is not None: names.update(storage.names)
        active_cover=cover if stage.get("cover_on",False) else None
        if active_cover is not None: names.add("cover")
        if inputs.water_kg>0: names.update(("pot","water"))
        init=stage.get("initial_temperatures_C",{})
        if set(init)-names: raise ValueError("Initial temperature supplied for inactive node")
        if active_cover is not None and (previous is None or "cover" not in previous) and "cover" not in init:
            raise ValueError("Specify initial cover temperature at insertion")
        if previous is not None:
            shared=names & previous.keys()
            if set(init)&shared: raise ValueError("Cannot silently reset continuing nodes")
            if not (names-previous.keys())<=init.keys(): raise ValueError("Specify initial temperatures for newly added nodes")
            if "water" in shared and inputs.water_kg!=last_load:
                raise ValueError("Water mass change requires remove/add stages; mixing not supported")
            init={**{k:previous[k] for k in shared},**init}
        pr=stage["profile"]
        series,summary=simulate(design,selection,inputs,pr["time_s"],pr["aperture_W"],
                      ambient_profile_C=pr["ambient_C"],wind_profile_m_s=pr["wind_m_s"],
                      initial_temperatures_C=init,storage=storage,cover=active_cover)
        results.append({"stage":index+1,"name":stage["name"],"start_s":elapsed,
                        "summary":summary,"series":{k:v.tolist() for k,v in series.items()}})
        elapsed+=summary["duration_s"]
        previous=summary["final_temperature_C"]; last_load=inputs.water_kg
        if summary["termination_reason"]!="schedule_end": break
    return {"schema_version":1,"model_version":MODEL_VERSION,"project":p,
            "materials":selected_records(selection),"stages":results,"elapsed_s":elapsed,
            "completed":len(results)==len(p["stages"]) and results[-1]["summary"]["termination_reason"]=="schedule_end",
            "termination":results[-1]["summary"]["termination_reason"],
            "validated":False}

def profile_from_csv(raw):
    import csv,io
    if isinstance(raw,bytes): raw=raw.decode("utf-8-sig")
    reader=csv.DictReader(io.StringIO(raw))
    fields=("time_s","aperture_W","ambient_C","wind_m_s")
    if reader.fieldnames is None or len(reader.fieldnames)!=len(fields) or set(reader.fieldnames)!=set(fields):
        raise ValueError("CSV requires time_s,aperture_W,ambient_C,wind_m_s")
    rows={k:[] for k in fields}
    for row in reader:
        if None in row or any(row[k] is None for k in fields): raise ValueError("Invalid CSV row")
        for k in fields: rows[k].append(float(row[k]))
        if len(rows["time_s"])>1441: raise ValueError("Too many CSV rows")
    return rows

def profile_from_site(design,materials,latitude,longitude,altitude_m,start,duration_s,rear=0,
                      dni=None,dhi=None,specular=None,ambient_C=25.,wind_m_s=1.):
    t,q=solar_profile(design,materials,latitude,longitude,altitude_m,start,duration_s,rear,dni,dhi,specular)
    return {"time_s":t.tolist(),"aperture_W":q.tolist(),"ambient_C":[ambient_C]*len(t),"wind_m_s":[wind_m_s]*len(t)}
