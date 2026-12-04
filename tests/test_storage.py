import pytest
import numpy as np
from dataclasses import asdict
from solarcooklab.storage import preset,StorageSpec
from solarcooklab.geometry import BoxDesign,build_components
from solarcooklab.materials import MATERIAL_CHOICES
from solarcooklab.thermal import simulate,ThermalInputs
from solarcooklab.project import template,run_project,load_project
M={k:v[0] for k,v in MATERIAL_CHOICES.items()}
D=BoxDesign(glazing_layers=2)
S=preset("Dodoma soapstone (CS)",20)
def test_mass_and_geometry():
    assert S.mass(D)==pytest.approx(.25*.02*2796)
    assert S.record(D)["heat_capacity_J_K"]==pytest.approx(S.mass(D)*1074)
    with pytest.raises(ValueError): preset("Dodoma soapstone (CS)",250).validate_design(D)
def test_equilibrium_and_conservation():
    s,r=simulate(D,M,ThermalInputs(water_kg=0,sky_depression_K=0),[0,1200],[0,0],storage=S)
    assert np.allclose(s["storage_C"],25)
    s,r=simulate(D,M,ThermalInputs(water_kg=0),[0,7200],[300,300],storage=S)
    assert s["storage_C"][-1]>25
    assert r["max_abs_energy_residual_J"]<.01
    assert r["storage_diagnostics"]["max_abs_storage_residual_J"]<.1
    assert s["storage_1_C"][-1]>s["storage_4_C"][-1]
def test_discharge_and_state_transfer():
    p=template()
    p["storage"]=asdict(S)
    r=run_project(p)
    first,second=[x["summary"] for x in r["stages"]]
    assert second["initial_temperature_C"]["storage_1"]==pytest.approx(first["final_temperature_C"]["storage_1"])
    assert second["storage_diagnostics"]["gross_return_to_absorber_J"]>0
    assert second["storage_diagnostics"]["final_mean_C"]<first["storage_diagnostics"]["final_mean_C"]
def test_loaded_double_glass_indices():
    s,r=simulate(D,M,ThermalInputs(),[0,600],[200,200],storage=S)
    assert "outer_glass_C" in s and "water_C" in s
    assert r["max_abs_energy_residual_J"]<.01
def test_storage_cad():
    pytest.importorskip("cadquery")
    parts=build_components(D,S)
    assert parts["storage"].val().Volume()==pytest.approx(.25*.02*1e9)
    assert parts["absorber"].val().BoundingBox().zmin==pytest.approx(20)
    for k,v in parts.items():
        if k!="storage": assert v.val().intersect(parts["storage"].val()).Volume()<1e-4
def test_storage_ui():
    pytest.importorskip("streamlit")
    pytest.importorskip("cadquery")
    from pathlib import Path
    from streamlit.testing.v1 import AppTest
    a=AppTest.from_file(str(Path(__file__).resolve().parents[1]/"streamlit_app.py"),default_timeout=90).run()
    a.number_input(key="tes_charge").set_value(.25).run()
    a.number_input(key="tes_discharge").set_value(.25).run()
    a.button(key="tes_run").click().run()
    assert not a.exception and not a.error
    assert any(x.label=="Save storage project" for x in a.get("download_button"))
