import numpy as np
import pytest
from dataclasses import replace
from solarcooklab.geometry import BoxDesign
from solarcooklab.materials import MATERIAL_CHOICES
from solarcooklab.thermal import ThermalInputs, simulate, solar_profile

D=BoxDesign()
M={k:v[0] for k,v in MATERIAL_CHOICES.items()}

def test_dark_equilibrium():
    s,r=simulate(D,M,ThermalInputs(sky_depression_K=0),[0,600],[0,0])
    for k in r["final_temperature_C"]:
        assert r["final_temperature_C"][k]==pytest.approx(25,abs=1e-8)

def test_energy_conservation_isolated():
    u=ThermalInputs(water_kg=0,h_outside_base_W_m2K=0,wind_coefficient=0,sky_depression_K=0)
    # Sky radiation remains a boundary; test exact energy accounting with signed losses.
    s,r=simulate(D,M,u,[0,1800],[200,200])
    assert r["max_abs_energy_residual_J"]<.01
    assert r["absorbed_energy_J"]==pytest.approx(1800*200*(.06+.86*.96*.8))
    assert "water_C" not in s

def test_heating_and_boiling_event():
    u=ThermalInputs(initial_C=30,ambient_C=30,boiling_C=50,water_kg=.1,pot_water_W_K=20,pot_contact_W_K=10)
    s,r=simulate(D,M,u,[0,7200],[500,500])
    assert r["boiling_reached"]
    assert r["duration_s"]<7200
    assert s["water_C"][-1]==pytest.approx(50,abs=1e-6)
    assert np.max(s["water_C"])<=50+1e-6
    assert r["max_abs_energy_residual_J"]<.01

def test_time_varying_and_tolerance():
    t=[0,600,1200,1800]; q=[0,200,100,0]
    u=ThermalInputs(sky_depression_K=0)
    s,r=simulate(D,M,u,t,q)
    _,r2=simulate(D,M,u,t,q,rtol=1e-9,max_step_s=30)
    assert r["incident_energy_J"]==pytest.approx(180000,rel=1e-5)
    assert r["final_temperature_C"]["water"]>25
    assert r["final_temperature_C"]["water"]==pytest.approx(r2["final_temperature_C"]["water"],abs=.02)
    assert r["max_abs_energy_residual_J"]<.01

def test_unknown_glass_and_invalid_profile():
    m=dict(M,glass="Borosilicate glass")
    with pytest.raises(ValueError,match="absorptance"):
        simulate(D,m,ThermalInputs(),[0,60],[100,100])
    simulate(D,m,ThermalInputs(glass_absorptance_override=.04),[0,60],[100,100])
    with pytest.raises(ValueError):
        simulate(D,M,ThermalInputs(),[0,0],[100,100])

def test_solar_time_series():
    t,q=solar_profile(D,M,-7.77,35.69,1600,"2026-12-04T12:00:00+03:00",600,step_s=300,samples=16)
    assert list(t)==[0,300,600]
    assert np.all(q>0)
    t,q=solar_profile(D,M,-7.77,35.69,1600,"2026-12-04T00:00:00+03:00",600,step_s=300,samples=16)
    assert np.all(q==0)
