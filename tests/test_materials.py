from dataclasses import replace
import pytest
from solarcooklab.materials import (MATERIALS, MATERIAL_CHOICES, selected_records,
                                    component_estimates, SOURCES, UNITS, p)

def test_catalogue():
    assert len(MATERIALS) == 9
    assert set(MATERIAL_CHOICES) == {"insulation","absorber","glass","reflector"}
    for m in MATERIALS.values():
        assert m.diffusivity_m2_s > 0
        for key, datum in m.record()["properties"].items():
            if datum is not None:
                assert datum["unit"] == UNITS[key]
                assert datum["source_url"] == SOURCES[datum["source"]]

def test_optical_balance_and_missing():
    glass = MATERIALS["Soda-lime glass"]
    assert glass.solar_transmittance.value + glass.solar_absorptance.value + glass.solar_reflectance.value == pytest.approx(1)
    assert MATERIALS["Mineral wool"].emissivity is None
    with pytest.raises(ValueError):
        replace(glass, solar_transmittance=p(1.1,"float_optics","invalid"))

def test_mass_capacity():
    selection = {k: v[0] for k,v in MATERIAL_CHOICES.items()}
    result = component_estimates(selection, {k:1e6 for k in selection})
    assert result["absorber"]["mass_kg"] == pytest.approx(2.7)
    assert result["absorber"]["heat_capacity_J_K"] == pytest.approx(2419.2)
    with pytest.raises(ValueError):
        selected_records({"insulation":"Soda-lime glass"})
    with pytest.raises(ValueError):
        component_estimates(selection,{k:0 for k in selection})
