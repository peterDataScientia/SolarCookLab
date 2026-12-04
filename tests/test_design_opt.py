from dataclasses import asdict
import pytest
from solarcooklab.project import template
from solarcooklab.storage import preset as sp
from solarcooklab.cover import preset as cp
from solarcooklab.design_opt import optimize_project,pareto,component_masses
from solarcooklab.geometry import BoxDesign,build_components
from solarcooklab.materials import resolve_material

def base():
    p=template();p["stages"][1]["thermal_overrides"]={"water_kg":1}
    p["stages"][1]["initial_temperatures_C"]={"pot":25,"water":25}
    return p

def test_grid_and_constraints():
    p=base()
    r=optimize_project(p,[None,sp("Dodoma soapstone (CS)",20)],[None,cp("Mineral wool",50)],[50,100])
    assert r["grid_size"]==8 and r["evaluated"]==8
    assert r["pareto_ids"] and r["best_thermal_id"]
    assert len(r["projects"])==8 and not r["excluded"]
    assert all(x["energy_residual_J"]<.1 for x in r["ranking"])
    limited=optimize_project(p,[None],[None],[50],max_mass_kg=1)
    assert not limited["ranking"] and limited["excluded"][0]["reason"]=="mass limit"
    with pytest.raises(ValueError,match="Budget"): optimize_project(p,[None],[None],[50],max_cost=1)

def test_pareto():
    rows=[dict(id="A",peak_water_C=50,total_mass_kg=10,material_cost=10),dict(id="B",peak_water_C=60,total_mass_kg=10,material_cost=20),dict(id="C",peak_water_C=40,total_mass_kg=20,material_cost=30)]
    assert pareto(rows)==["B"]
    assert pareto(rows,True)==["A","B"]

def test_pricing():
    p=base()
    r=optimize_project(p,[None],[None],[50],prices={"wall:Mineral wool":100})
    assert r["ranking"][0]["material_cost"]==pytest.approx(100*r["ranking"][0]["wall_mass_kg"])
    r=optimize_project(p,[None],[None],[50],prices={})
    assert r["evaluated"]==0 and "Missing price" in r["excluded"][0]["reason"]

def test_mass_matches_cad():
    pytest.importorskip("cadquery")
    d=BoxDesign(glazing_layers=2);p=base()
    s=sp("Dodoma soapstone (CS)",20);c=cp("Mineral wool",50)
    mass=component_masses(d,p["materials"],s,c)
    parts=build_components(d,s,c)
    for key,part in parts.items():
        density=s.density_kg_m3 if key=="storage" else c.density_kg_m3 if key=="cover" else resolve_material(key,p["materials"][key]).density.value
        assert mass[key]==pytest.approx(part.val().Volume()*1e-9*density)

def test_optimizer_ui():
    pytest.importorskip("streamlit");pytest.importorskip("cadquery")
    from pathlib import Path
    from streamlit.testing.v1 import AppTest
    a=AppTest.from_file(str(Path(__file__).resolve().parents[1]/"streamlit_app.py"),default_timeout=90).run()
    a.number_input(key="tes_charge").set_value(.25).run()
    a.number_input(key="tes_discharge").set_value(.25).run()
    a.button(key="tes_run").click().run()
    a.text_input(key="joint_storage_mm").set_value("20").run()
    a.text_input(key="joint_cover_mm").set_value("50").run()
    a.text_input(key="joint_wall_mm").set_value("50").run()
    a.button(key="joint_run").click().run()
    assert not a.exception and not a.error
    assert any(x.label=="Save candidate project" for x in a.get("download_button"))
