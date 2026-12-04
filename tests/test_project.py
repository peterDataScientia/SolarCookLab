import pytest
from solarcooklab.project import template,load_project,dumps_project,run_project,profile_from_csv
from solarcooklab.materials import selected_records,MATERIAL_CHOICES
from solarcooklab.geometry import BoxDesign
from solarcooklab.thermal import ThermalInputs,simulate
M={k:v[0] for k,v in MATERIAL_CHOICES.items()}

def test_project_roundtrip_and_continuation():
    r=run_project(load_project(dumps_project(template())))
    assert r["completed"] and len(r["stages"])==2
    a,b=[s["summary"] for s in r["stages"]]
    assert a["final_temperature_C"]==pytest.approx(b["initial_temperature_C"])
    assert b["final_temperature_C"]["absorber"]<a["final_temperature_C"]["absorber"]
    assert max(a["max_abs_energy_residual_J"],b["max_abs_energy_residual_J"])<.01

def test_variable_boundaries_and_restart():
    s,r=simulate(BoxDesign(),M,ThermalInputs(water_kg=0,sky_depression_K=0),[0,600],[0,0],
        ambient_profile_C=[25,40],wind_profile_m_s=[0,3],initial_temperatures_C={"absorber":50})
    assert s["ambient_C"][-1]==40 and s["wind_m_s"][-1]==3
    assert r["initial_temperature_C"]["absorber"]==50
    assert r["max_abs_energy_residual_J"]<.01

def test_custom_material_isolation():
    p=template()
    p["materials"]["insulation"]={"label":"Local sample","description":"Illustrative test","properties":{
        k:{"value":v,"source":"user test","basis":"synthetic"} for k,v in [("density",100),("conductivity",.06),("specific_heat",1000)]}}
    r=run_project(p)
    assert r["materials"]["insulation"]["label"]=="Local sample"
    assert r["materials"]["insulation"]["properties"]["density"]["status"]=="user_supplied"
    assert selected_records(M)["insulation"]["label"]!="Local sample"

def test_csv_and_schema():
    p=template()
    p["stages"][0]["profile"]=profile_from_csv("time_s,aperture_W,ambient_C,wind_m_s\n0,0,25,1\n300,100,26,2\n")
    assert load_project(p)["stages"][0]["profile"]["time_s"]==[0.,300.]
    p["schema_version"]=2
    with pytest.raises(ValueError): load_project(p)
    with pytest.raises(ValueError): load_project('{"schema_version":1,"schema_version":1}')

def test_boil_stops_schedule():
    p=template()
    p["thermal_inputs"].update(water_kg=.1,boiling_C=50,pot_water_W_K=20,pot_contact_W_K=10)
    p["stages"][0]["profile"]["aperture_W"]=[500,500,500]
    r=run_project(p)
    assert not r["completed"] and r["termination"]=="boiling_threshold"
    assert len(r["stages"])==1

def test_load_insertion_requires_explicit_temperatures():
    p=template()
    p["stages"][1]["thermal_overrides"]={"water_kg":1}
    with pytest.raises(ValueError,match="newly added"): run_project(p)
    p["stages"][1]["initial_temperatures_C"]={"pot":25,"water":25}
    r=run_project(p)
    assert r["stages"][1]["summary"]["initial_temperature_C"]["water"]==25

def test_workspace():
    pytest.importorskip("cadquery")
    pytest.importorskip("streamlit")
    from pathlib import Path
    from streamlit.testing.v1 import AppTest
    app=AppTest.from_file(str(Path(__file__).resolve().parents[1]/"streamlit_app.py"),default_timeout=90).run()
    app.button(key="run_project_schedule").click().run()
    assert not app.exception
    assert not app.error
    assert any("project results" in x.label.lower() for x in app.get("download_button"))
