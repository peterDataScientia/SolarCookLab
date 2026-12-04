import pytest
import numpy as np
from solarcooklab.thermal import ThermalInputs,simulate
from solarcooklab.geometry import BoxDesign
from solarcooklab.materials import MATERIAL_CHOICES
from solarcooklab.model_assessment import prepare,predict,assess,TRAIN,NOLOAD
from solarcooklab.project import run_project,template
M={k:v[0] for k,v in MATERIAL_CHOICES.items()}

def test_evaporation_mass_energy():
    u=ThermalInputs(water_kg=1,initial_C=94,ambient_C=30,boiling_C=95,evaporation_enabled=True,pot_solar_share=.2,air_leak_W_K=.5)
    s,r=simulate(BoxDesign(),M,u,[0,10800],[700,700])
    assert s["evaporated_water_kg"][-1]>0
    assert np.max(s["water_C"])<=95.0001
    assert np.all(np.diff(s["evaporated_water_kg"])>=-1e-8)
    assert r["max_abs_energy_residual_J"]<.5
    assert r["termination_reason"] in ("schedule_end","evaporation_mass_limit")
    assert s["remaining_water_kg"][-1]==pytest.approx(1-s["evaporated_water_kg"][-1])
    assert r["signed_air_leak_loss_J"]>0

def test_optical_bounds_and_energy():
    for day in (TRAIN,NOLOAD):
        p=prepare(day);assert np.all(p[3]>=0) and np.all(p[4]>=0)
        _,result,_=predict(p,[.5,1,.15])
        assert result["summary"]["max_abs_energy_residual_J"]<.5

def test_multistage_evaporation_rejected():
    p=template();p["thermal_inputs"]["evaporation_enabled"]=True
    with pytest.raises(ValueError): run_project(p)

def test_assessment():
    r=assess()
    assert not r["validated"]
    assert len(r["scaled_jacobian_singular_values"])==3
    assert 0<=r["parameters"]["reflector_capture_fraction"]<=1
    for name in ("loaded_fit","unloaded_fit","retrospective_test"):
        assert r[name]["summary"]["max_abs_energy_residual_J"]<.5
        assert r[name]["report"]["noninitial_matched"]>=2
