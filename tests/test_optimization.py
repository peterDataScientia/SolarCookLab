from dataclasses import replace
import numpy as np
import pytest
from solarcooklab.geometry import BoxDesign
from solarcooklab.materials import MATERIAL_CHOICES
from solarcooklab.radiation import SolarConditions,optical_power
from solarcooklab.thermal import ThermalInputs
from solarcooklab.optimization import optimize_reflector,compare_glazing,solar_schedule,reflector_rays

D=BoxDesign(reflector_angle=36,glazing_layers=2)
M={k:v[0] for k,v in MATERIAL_CHOICES.items()}
S=SolarConditions(74.09,156.29,967.52,183.97)

def test_snapshot_improvement():
    r=optimize_reflector(D,M,[0],[S],0,.81,angle_step=10,azimuth_step=30,coarse_samples=12,fine_samples=32)
    assert r["best"]["score"]>r["baseline"]["score"]
    b=r["best"]
    p=optical_power(replace(D,reflector_angle=b["angle_deg"]),replace(S,rear_azimuth_deg=b["rear_azimuth_deg"]),M,samples=32,specular_fraction=.81)
    assert p["total_aperture_W"]==pytest.approx(b["score"])

def test_period_and_dark_tie():
    suns=[S,replace(S,elevation_deg=60)]
    r=optimize_reflector(D,M,[0,600],suns,0,.81,angle_step=15,azimuth_step=45,coarse_samples=8,fine_samples=16)
    assert r["objective"]=="incident_aperture_energy_J"
    assert r["best"]["score"]>=r["baseline"]["score"]
    d=optimize_reflector(D,M,[0],[replace(S,elevation_deg=-10)],0,.81,angle_step=15,azimuth_step=45,coarse_samples=8,fine_samples=16)
    assert d["best"]==d["baseline"]
    assert d["improvement_percent"] is None

def test_glazing_comparison():
    r=compare_glazing(D,M,ThermalInputs(),[0,600],[S,S],0,.81,gaps_mm=(6,40),samples=16)
    assert len(r["ranking"])==4
    assert all(x["energy_residual_J"]<.01 for x in r["ranking"])
    assert {(x["glazing_layers"],x["air_gap_mm"]) for x in r["ranking"]}=={(1,0),(2,6),(2,12),(2,40)}
    assert r["best"]==r["ranking"][0]

def test_schedule():
    t,s=solar_schedule(-7.77,35.69,1600,"2026-12-04T12:00:00+03:00",600)
    assert len(t)==len(s)==3
    assert s[0].elevation_deg>50

def test_rays():
    d=BoxDesign(reflector_angle=90)
    s=SolarConditions(45,180,800,0)
    rays=reflector_rays(d,s)
    assert len(rays)==49
    assert any(r["intercepts_aperture"] for r in rays)
    for r in rays:
        if r["intercepts_aperture"]:
            assert abs(r["end"][2])<1e-9
    assert reflector_rays(d,replace(s,elevation_deg=-5))==[]
