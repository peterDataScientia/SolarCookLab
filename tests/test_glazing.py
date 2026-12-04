import json
import io
from zipfile import ZipFile
import pytest
from solarcooklab.geometry import BoxDesign, build_components
from solarcooklab.materials import MATERIAL_CHOICES
from solarcooklab.radiation import SolarConditions, optical_power
from solarcooklab.thermal import ThermalInputs, simulate

M={k:v[0] for k,v in MATERIAL_CHOICES.items()}
D=BoxDesign(glazing_layers=2,glazing_gap_mm=40)

def test_double_dimensions():
    assert D.glazing_height_mm==48
    assert D.outer_dimensions_mm==(600,600,348)
    for kwargs in ({"glazing_layers":3},{"glazing_layers":1.5},{"glazing_gap_mm":0}):
        with pytest.raises(ValueError):
            BoxDesign(**kwargs)

def test_double_cad():
    pytest.importorskip("cadquery")
    parts=build_components(D)
    glass=parts["glass"].val()
    solids=sorted(glass.Solids(),key=lambda x:x.BoundingBox().zmin)
    assert len(solids)==2
    assert solids[1].BoundingBox().zmin-solids[0].BoundingBox().zmax==pytest.approx(40)
    assert glass.Volume()==pytest.approx(2*600*600*4)
    for name,part in parts.items():
        if name!="glass":
            assert glass.intersect(part.val()).Volume()<1e-4

def test_double_optics():
    s=SolarConditions(45,180,0,100)
    a=optical_power(BoxDesign(),s,M)
    b=optical_power(D,s,M)
    assert b["transmitted_W"]==pytest.approx(a["transmitted_W"]*.86)
    assert b["glass_transmittance"]==pytest.approx(.86**2)

def test_double_thermal():
    s,r=simulate(D,M,ThermalInputs(sky_depression_K=0),[0,600],[0,0])
    assert len(r["final_temperature_C"])==7
    assert all(v==pytest.approx(25,abs=1e-8) for v in r["final_temperature_C"].values())
    s,r=simulate(D,M,ThermalInputs(gap_model="constant"),[0,1800],[200,200])
    assert r["max_abs_energy_residual_J"]<.01
    assert r["water_sensible_gain_J"]==pytest.approx(4186*(s["water_C"][-1]-25))
    assert r["glass_inner_absorbed_fraction"]==pytest.approx(.06*.86)
    assert r["glass_outer_absorbed_fraction"]==pytest.approx(.06)
    assert r["absorbed_energy_J"]==pytest.approx(200*1800*(.06+.06*.86+.86**2*.96*.8))
    assert r["coefficients"]["gap_conductance_W_K"]==pytest.approx(.36*.026*2/.04)

def test_double_empty_and_boiling():
    _,r=simulate(D,M,ThermalInputs(water_kg=0),[0,600],[200,200])
    assert len(r["final_temperature_C"])==5
    u=ThermalInputs(initial_C=30,ambient_C=30,boiling_C=50,water_kg=.1,pot_water_W_K=20,pot_contact_W_K=10)
    s,r=simulate(D,M,u,[0,7200],[500,500])
    assert r["boiling_reached"]
    assert s["water_C"][-1]==pytest.approx(50)
    assert r["water_sensible_gain_J"]==pytest.approx(.1*4186*20)

def test_double_export():
    pytest.importorskip("cadquery")
    from solarcooklab.studio import export_zip
    with ZipFile(io.BytesIO(export_zip(D,M))) as z:
        m=json.loads(z.read("design.json"))
        assert m["glazing"]["layers"]==2
        assert m["glazing"]["air_gap_mm"]==40
        assert m["component_estimates"]["glass"]["mass_kg"]==pytest.approx(7.2)
