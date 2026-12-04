import pytest
from solarcooklab.folaranmi import build_case,calibrate_and_check,TRAIN,TEST,FACTORS
from solarcooklab.project import run_project

def test_reported_geometry_and_area():
    p,obs,field=build_case(TRAIN,1.)
    assert p["design"]["length"]==600 and p["design"]["glazing_gap_mm"]==40
    assert p["thermal_inputs"]["glazing_area_m2"]==.36
    assert p["materials"]["insulation"]["properties"]["conductivity"]["value"]==.052
    assert p["stages"][0]["profile"]["aperture_W"][0]==pytest.approx(604.61*.36)
    s=run_project(p)["stages"][0]["summary"]
    assert s["glazing_area_m2"]==.36
    assert s["capacities_J_K"]["glass"]==pytest.approx(.36*.004*2500*840)
    assert s["max_abs_energy_residual_J"]<.01
    assert s["gap_diagnostics"]["aspect_ratio"]==pytest.approx(15)

def test_fit_and_frozen_transfer():
    r=calibrate_and_check()
    assert r["factor"] in FACTORS and r["fit_points"]==6
    assert r["fit_day"]==TRAIN and r["test_day"]==TEST
    for key in ("calibrated_train","held_out_test","no_load_transfer"):
        assert r[key]["factor"]==r["factor"]
        assert r[key]["report"]["noninitial_matched"]>=2
        assert r[key]["summary"]["max_abs_energy_residual_J"]<.01
    assert r["held_out_test"]["report"]["case_role"]=="held_out"
    assert r["no_load_transfer"]["field"]=="plate_C"
    assert not r["validated"]
