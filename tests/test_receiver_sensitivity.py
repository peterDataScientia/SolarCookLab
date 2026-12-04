import numpy as np
from scipy.integrate import trapezoid
import pytest
from solarcooklab.finned_receiver import ReceiverInputs,solve,_vertical_extra,_optical_profile
from solarcooklab.receiver_sensitivity import sensitivity

def test_vertical_gate_and_jacobian():
    a=np.array([200.,215.,230.,225.]);b=np.array([195.,212.,220.,230.]);g=np.ones(4)
    v,da,db=_vertical_extra(a,b,g,5.)
    assert v[0]==v[3]==0 and v[1]>0 and v[2]>0
    h=1e-5
    assert np.allclose(da,(_vertical_extra(a+h,b,g,5.)[0]-_vertical_extra(a-h,b,g,5.)[0])/(2*h),atol=1e-4)
    assert np.allclose(db,(_vertical_extra(a,b+h,g,5.)[0]-_vertical_extra(a,b-h,g,5.)[0])/(2*h),atol=1e-4)
    assert np.all(_vertical_extra(a,b,g,1.)[0]==0)

def test_optical_ramp_energy():
    t=np.array([0.,200.,600.]);q=np.array([200.,800.,500.])
    grid=np.linspace(0,600,6001);beam=np.interp(grid,t,q)
    for tilt in (-.3,.3):
        u=ReceiverInputs(optical_fraction=.3,optical_time_tilt=tilt)
        fn=_optical_profile(t,q,u)
        power=beam*np.array([fn(x) for x in grid])
        assert trapezoid(power,grid)==pytest.approx(.3*trapezoid(beam,grid),rel=1e-6)
    with pytest.raises(ValueError): _optical_profile(t,q,ReceiverInputs(optical_fraction=1.,optical_time_tilt=.4))

def test_solid_state_identical_and_energy():
    a=solve([0,300],[100,100],[30,30],[30,30,30],ReceiverInputs(mesh_mm=10))
    b=solve([0,300],[100,100],[30,30],[30,30,30],ReceiverInputs(mesh_mm=10,liquid_vertical_multiplier=10))
    assert np.allclose(a["series"]["absorber_C"],b["series"]["absorber_C"],atol=1e-5)
    assert b["summary"]["peak_extra_upward_heat_transfer_W"]==0.
    c=solve([0,300],[100,100],[30,30],[245,235,220],ReceiverInputs(mesh_mm=10,liquid_vertical_multiplier=5))
    assert c["summary"]["peak_extra_upward_heat_transfer_W"]>0.
    assert c["summary"]["max_abs_energy_residual_J"]<.1

def test_sensitivity_report():
    import json
    r=sensitivity(names=("potatoes",),scenarios=("baseline","liquid_2x","late_weighted"),mesh_mm=10)
    json.dumps(r,allow_nan=False)
    assert len(r["rows"])==3 and not r["validated"]
    for v in r["rows"]: assert v["energy_residual_J"]<.1
    b=r["rows"][0];assert b["paired_rmse_C"]==b["baseline_paired_rmse_C"]
