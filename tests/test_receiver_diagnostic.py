import json
import numpy as np
import pytest
from solarcooklab.finned_receiver import ReceiverInputs,solve,experiment,_conductivity_correction
from solarcooklab.receiver_diagnostic import diagnostic

def test_prescribed_boundary_and_closure():
    r=solve([0,300,600],[0,0,0],[30,30,30],[30,30,30],ReceiverInputs(mesh_mm=10),
            absorber_boundary_C=[30,180,210])
    s=r["series"]
    assert np.allclose(s["absorber_C"],np.interp(s["time_s"],[0,300,600],[30,180,210]))
    assert s["boundary_heat_J"][-1]>0
    assert "absorbed_J" not in s and "incident_J" not in s
    assert r["summary"]["max_abs_energy_residual_J"]<.1
    assert r["summary"]["boundary_mode"]=="prescribed_absorber"
    with pytest.raises(ValueError): solve([0,600],[1,1],[30,30],[30,30,30],absorber_boundary_C=[30,200])

def test_conductivity_jacobian():
    a=np.array([215.,225.,205.]);b=np.array([220.,213.,215.])
    area=np.array([.01,.02,.03]);ra=np.full(3,.005);rb=np.full(3,.003);c=np.full(3,.002)
    g=area/(ra+rb+c);pa=np.array([1.,1.,0.]);pb=np.array([1.,0.,1.])
    def calc(x,y): return _conductivity_correction(x,y,area,ra,rb,c,g,pa,pb,2.)
    q,da,db=calc(a,b);h=1e-5
    assert np.allclose(da,(calc(a+h,b)[0]-calc(a-h,b)[0])/(2*h),atol=1e-5)
    assert np.allclose(db,(calc(a,b+h)[0]-calc(a,b-h)[0])/(2*h),atol=1e-5)
    assert np.max(abs(_conductivity_correction(a,b,area,ra,rb,c,g,pa,pb,1.)[0]))<1e-12

def test_variable_k_hot_boundary():
    r=solve([0,300],[0,0],[30,30],[240,225,220],ReceiverInputs(mesh_mm=10,liquid_conductivity_ratio=2),
            absorber_boundary_C=[240,250])
    assert r["summary"]["max_abs_energy_residual_J"]<.1
    assert r["series"]["boundary_heat_J"][-1]>0

def test_diagnostic_report():
    r=diagnostic(names=("potatoes",),scenarios=("baseline","liquid_k_2x","contact_zero"),mesh_mm=10)
    json.dumps(r,allow_nan=False)
    assert len(r["rows"])==3 and not r["validated"]
    assert all("absorber_C" not in c["metrics"] for c in r["cases"].values())
    assert all(v["energy_residual_J"]<.1 for v in r["rows"])
    assert all(v["total_count"]==22 for v in r["rows"])
