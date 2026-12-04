import pytest
from solarcooklab.geometry import BoxDesign
from solarcooklab.materials import MATERIAL_CHOICES
from solarcooklab.radiation import SolarConditions, optical_power, site_conditions

M = {k:v[0] for k,v in MATERIAL_CHOICES.items()}

def test_night():
    p = optical_power(BoxDesign(), SolarConditions(-10,0,800,100), M)
    assert p["total_aperture_W"] == 0

def test_diffuse_and_optical_budget():
    p = optical_power(BoxDesign(), SolarConditions(45,180,0,100), M)
    assert p["diffuse_aperture_W"] == pytest.approx(25)
    assert p["transmitted_W"] == pytest.approx(21.5)
    assert p["absorber_potential_W"] == pytest.approx(20.64)

def test_vertical_reflector():
    d = BoxDesign(reflector_angle=90)
    s = SolarConditions(45,180,800,0)
    p = optical_power(d,s,M,samples=192)
    assert p["direct_shaded_fraction"] == 0
    assert p["reflected_aperture_W"] > 0
    assert p["reflected_aperture_W"] <= p["reflector_incident_W"]*.81+1e-9
    assert p["direct_aperture_W"] == pytest.approx(800*2**-.5*.25)
    q = optical_power(d,s,M,samples=96)
    assert abs(p["reflector_intercept_fraction"]-q["reflector_intercept_fraction"]) < .03

def test_rear_shadow():
    p = optical_power(BoxDesign(reflector_angle=90), SolarConditions(35,0,800,0), M)
    assert p["direct_shaded_fraction"] > 0
    assert p["reflected_aperture_W"] == 0

def test_mirror_unknown():
    m = dict(M,reflector="Mirror glass")
    with pytest.raises(ValueError):
        optical_power(BoxDesign(),SolarConditions(45,180,800,0),m)
    with pytest.raises(ValueError):
        optical_power(BoxDesign(),SolarConditions(45,180,800,0),m,specular_fraction=.99)

def test_pvlib_site():
    s = site_conditions(-7.77,35.69,1600,"2026-12-04T12:00:00+03:00")
    assert 50 < s.elevation_deg <= 90
    assert s.dni_W_m2 > 0 and s.dhi_W_m2 >= 0
    with pytest.raises(ValueError):
        site_conditions(-7.77,35.69,1600,"2026-12-04T12:00:00")
