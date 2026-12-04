import pytest
import numpy as np
from dataclasses import asdict,replace
from solarcooklab.storage import StorageSpec
from solarcooklab.pcm import enthalpy,temperature,liquid_fraction
from solarcooklab.thermal import simulate,ThermalInputs
from solarcooklab.geometry import BoxDesign
from solarcooklab.materials import MATERIAL_CHOICES
from solarcooklab.project import run_project,template

S=StorageSpec("Synthetic PCM",900,1800,.2,20,"Synthetic scenario","Effective module test values",solidus_C=50,liquidus_C=52,latent_heat_J_kg=100000,liquid_cp_J_kgK=2200,liquid_k_W_mK=.3)
D=BoxDesign(glazing_layers=2)
M={k:v[0] for k,v in MATERIAL_CHOICES.items()}

def test_enthalpy_inverse():
    T=np.array([-10,0,49,50,51,52,53,90])
    assert np.allclose(temperature(S,enthalpy(S,T)),T)
    assert enthalpy(S,52)-enthalpy(S,50)==pytest.approx(104000)
    assert np.allclose(liquid_fraction(S,[49,50,51,52,53]),[0,0,.5,1,1])
    with pytest.raises(ValueError): replace(S,liquidus_C=50)
    with pytest.raises(ValueError): replace(S,liquid_k_W_mK=None)

def test_pcm_equilibrium_and_charge():
    u=ThermalInputs(water_kg=0,initial_C=51,ambient_C=51,sky_depression_K=0)
    series,r=simulate(D,M,u,[0,600],[0,0],storage=S)
    assert np.allclose(series["pcm_liquid_fraction"],.5)
    u=replace(u,initial_C=25,ambient_C=25)
    series,r=simulate(D,M,u,[0,14400],[450,450],storage=S)
    assert series["pcm_liquid_fraction"][-1]>.5
    assert r["max_abs_energy_residual_J"]<.01
    assert r["storage_diagnostics"]["max_abs_storage_residual_J"]<.1
    sd=r["storage_diagnostics"]
    assert sd["net_energy_change_J"]==pytest.approx(sd["latent_energy_change_J"]+sd["sensible_energy_change_J"],abs=.01)

def test_partial_melt_continuity():
    p=template();p["storage"]=asdict(S)
    p["thermal_inputs"].update(initial_C=51,ambient_C=51,sky_depression_K=0)
    for stage in p["stages"]:
        stage["profile"]={"time_s":[0,600],"aperture_W":[0,0],"ambient_C":[51,51],"wind_m_s":[1,1]}
    r=run_project(p)
    a,b=[x["summary"]["storage_diagnostics"] for x in r["stages"]]
    assert a["final_liquid_fraction"]==pytest.approx(.5)
    assert b["initial_liquid_fraction"]==pytest.approx(a["final_liquid_fraction"])
    assert b["final_liquid_fraction"]==pytest.approx(.5)

def test_solidification():
    u=ThermalInputs(water_kg=0,initial_C=60,ambient_C=20)
    series,r=simulate(D,M,u,[0,21600],[0,0],storage=S)
    assert series["pcm_liquid_fraction"][0]==1
    assert series["pcm_liquid_fraction"][-1]<.1
    assert r["storage_diagnostics"]["latent_energy_change_J"]<0
    assert r["max_abs_energy_residual_J"]<.01
