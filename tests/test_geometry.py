import math
import pytest
from solarcooklab.geometry import BoxDesign, build_components, export_design


def test_default_dimensions():
    d = BoxDesign()
    assert d.aperture_area_m2 == pytest.approx(0.25)
    assert d.cavity_volume_m3 == pytest.approx(0.0625)
    assert d.outer_dimensions_mm == (600, 600, 304)


@pytest.mark.parametrize("kwargs", [
    {"length": 0}, {"width": -1}, {"glass": math.nan},
    {"reflector_angle": 91}, {"absorber": 250},
])
def test_invalid_parameters(kwargs):
    with pytest.raises(ValueError):
        BoxDesign(**kwargs)


def test_solids_and_export(tmp_path):
    pytest.importorskip("cadquery")
    d = BoxDesign()
    parts = build_components(d)
    assert set(parts) == {"insulation", "glass", "absorber", "reflector"}
    for part in parts.values():
        assert part.val().isValid()
        assert part.val().Volume() > 0
    from itertools import combinations
    for a, b in combinations(parts.values(), 2):
        common = a.val().intersect(b.val())
        assert common.Volume() < 1e-4
    assert parts["insulation"].val().Volume() == pytest.approx(
        600*600*300 - 500*500*250)
    export_design(d, tmp_path)
    for name in ("solar_box_cooker.step", "design.json",
                 "insulation.stl", "glass.stl", "absorber.stl", "reflector.stl"):
        assert (tmp_path / name).stat().st_size > 0
