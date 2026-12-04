import pytest
import numpy as np
from dataclasses import replace
from solarcooklab.convection import hollands_nusselt,gap_state,standard_pressure_pa,air_properties
from solarcooklab.geometry import BoxDesign
from solarcooklab.materials import MATERIAL_CHOICES
from solarcooklab.thermal import ThermalInputs,simulate
from solarcooklab.optimization import compare_glazing
from solarcooklab.radiation import SolarConditions

M={k:v[0] for k,v in MATERIAL_CHOICES.items()}

def test_hollands_limits():
    for ra in (-100000,0,1708):
        assert hollands_nusselt(ra)==1
    assert hollands_nusselt(5830)==pytest.approx(1+1.44*(1-1708/5830))
    assert hollands_nusselt(100000)==pytest.approx(1+1.44*(1-1708/100000)+(100000/5830)**(1/3)-1)
    assert hollands_nusselt(100000)>hollands_nusselt(10000)>1

def test_dry_air_and_pressure():
    p=standard_pressure_pa(1600)
    assert 82000<p<85000
    rho,nu,alpha,k=air_properties(300,101325)
    assert rho==pytest.approx(1.177,rel=.01)
    assert .025<k<.028
    low=gap_state(330,300,.03,.36,p)
    sea=gap_state(330,300,.03,.36,101325)
    assert low["rayleigh"]<sea["rayleigh"]
    assert low["rayleigh"]/sea["rayleigh"]==pytest.approx((p/101325)**2)

def test_gap_regimes():
    stable=gap_state(300,330,.04,.36)
    assert stable["rayleigh"]<0 and stable["nusselt"]==1
    assert gap_state(330,300,.006,.36)["nusselt"]==1
    assert gap_state(330,300,.04,.36)["nusselt"]>2
    constant=gap_state(330,300,.04,.36,model="constant")
    assert constant["conductance_W_K"]==pytest.approx(.36*2*.026/.04)

def test_dynamic_energy_balance():
    d=BoxDesign(glazing_layers=2,glazing_gap_mm=40)
    s,r=simulate(d,M,ThermalInputs(),[0,3600],[300,300])
    assert r["max_abs_energy_residual_J"]<.01
    assert s["gap_nusselt"][0]==1
    assert np.max(s["gap_nusselt"])>1
    assert r["gap_diagnostics"]["screening_flags"]
    assert not r["gap_diagnostics"]["within_screening_envelope"]
    assert r["coefficients"]["gap_conductance_W_K"]==pytest.approx(s["gap_conductance_W_K"][-1])

def test_screening_and_legacy():
    d=BoxDesign(glazing_layers=2,glazing_gap_mm=12)
    u=ThermalInputs(air_pressure_pa=standard_pressure_pa(1600))
    sun=SolarConditions(60,180,800,100)
    r=compare_glazing(d,M,u,[0,900],[sun,sun],0,.81,gaps_mm=(12,40),samples=16)
    assert r["best_within_gap_screening"]["within_gap_screening"]
    assert not next(x for x in r["ranking"] if x["air_gap_mm"]==40)["within_gap_screening"]
    s,legacy=simulate(d,M,replace(u,gap_model="constant"),[0,600],[200,200])
    assert np.all(s["gap_nusselt"]==2)
    assert legacy["gap_diagnostics"]["model"]=="constant"

def test_single_invariance():
    d=BoxDesign()
    s,r=simulate(d,M,ThermalInputs(),[0,600],[200,200])
    _,c=simulate(d,M,ThermalInputs(gap_model="constant"),[0,600],[200,200])
    assert r["final_temperature_C"]==c["final_temperature_C"]
    assert r["gap_diagnostics"] is None
