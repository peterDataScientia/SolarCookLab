import pytest
import numpy as np
from dataclasses import asdict
from solarcooklab.cover import preset,exterior_state
from solarcooklab.storage import preset as storage_preset
from solarcooklab.geometry import BoxDesign,build_components
from solarcooklab.materials import MATERIAL_CHOICES
from solarcooklab.thermal import ThermalInputs,simulate
from solarcooklab.project import template,run_project,load_project
M={k:v[0] for k,v in MATERIAL_CHOICES.items()}
C=preset("Mineral wool",50)
D=BoxDesign(glazing_layers=2)
S=storage_preset("Dodoma soapstone (CS)",20)
def test_cover_equilibrium():
    s,r=simulate(D,M,ThermalInputs(water_kg=0,sky_depression_K=0),[0,600],[0,0],cover=C)
    assert np.allclose(s["cover_C"],25)
    assert np.allclose(s["cover_surface_C"],25)
    assert abs(r["signed_top_loss_J"])<.01
def test_surface_balance():
    T,q=exterior_state(350,300,290,9,.36,2.,.9)
    assert 290<T<350
    assert q==pytest.approx(2*(350-T),abs=1e-6)
def test_dark_only_and_ledger():
    u=ThermalInputs(water_kg=0)
    with pytest.raises(ValueError,match="Opaque"): simulate(D,M,u,[0,600],[0,1],cover=C)
    s,r=simulate(D,M,u,[0,3600],[0,0],initial_temperatures_C={"absorber":120,"outer_glass":50},storage=S,cover=C)
    assert r["max_abs_energy_residual_J"]<.01
    assert r["cover_diagnostics"]["max_abs_cover_residual_J"]<.01
    assert r["signed_top_loss_J"]+r["signed_wall_loss_J"]==pytest.approx(r["signed_external_loss_J"],abs=.01)
def test_stage_installation_and_removal():
    p=template();p["cover"]=asdict(C)
    p["stages"][1]["cover_on"]=True
    with pytest.raises(ValueError,match="initial cover"): run_project(p)
    p["stages"][1]["initial_temperatures_C"]={"cover":20}
    r=run_project(p)
    assert r["stages"][1]["summary"]["initial_temperature_C"]["absorber"]==pytest.approx(r["stages"][0]["summary"]["final_temperature_C"]["absorber"])
    assert r["stages"][1]["summary"]["initial_temperature_C"]["cover"]==20
    p["stages"].append(template()["stages"][1])
    assert "cover" not in run_project(p)["stages"][2]["summary"]["final_temperature_C"]
def test_cover_retains_heat():
    p=template();p["storage"]=asdict(S)
    r0=run_project(p);p["cover"]=asdict(C)
    p["stages"][1]["cover_on"]=True;p["stages"][1]["initial_temperatures_C"]={"cover":20}
    r1=run_project(p)
    assert r1["stages"][1]["summary"]["storage_diagnostics"]["final_mean_C"]>r0["stages"][1]["summary"]["storage_diagnostics"]["final_mean_C"]
    assert r1["stages"][1]["summary"]["signed_top_loss_J"]<r0["stages"][1]["summary"]["signed_top_loss_J"]
def test_covered_cad():
    pytest.importorskip("cadquery")
    parts=build_components(D,S,C)
    assert parts["cover"].val().Volume()==pytest.approx(C.record(D)["volume_m3"]*1e9)
    for k,v in parts.items():
        if k!="cover": assert v.val().intersect(parts["cover"].val()).Volume()<1e-4
def test_cover_ui():
    pytest.importorskip("streamlit");pytest.importorskip("cadquery")
    from pathlib import Path
    from streamlit.testing.v1 import AppTest
    a=AppTest.from_file(str(Path(__file__).resolve().parents[1]/"streamlit_app.py"),default_timeout=90).run()
    a.checkbox(key="tes_cover_on").set_value(True).run()
    a.number_input(key="tes_charge").set_value(.25).run()
    a.number_input(key="tes_discharge").set_value(.25).run()
    a.button(key="tes_run").click().run()
    assert not a.exception and not a.error
    assert any(x.label=="Save storage project" for x in a.get("download_button"))
